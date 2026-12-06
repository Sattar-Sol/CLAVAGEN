"""Population-database absence check (CLAVAGEN 1.0.4).

A variant that Ensembl VEP does not link to a gnomAD frequency is not automatically "absent". Insertions and
deletions in particular can be written in more than one equivalent way, and VEP's co-located variant matching
can miss them. Before PM2 is assessed, this module therefore:

1. takes the variant's genomic position from VEP and the surrounding reference sequence from Ensembl;
2. lists every gnomAD v4 variant in a window around it (gnomAD GraphQL API, ``region`` query) and compares
   each one with the patient's variant by the sequence it produces (two descriptions are the same variant if
   they turn the reference window into the same sequence - this is equivalent to left-aligning and trimming
   both, and does not depend on how either was written);
3. if a match is found, uses its frequencies (overall, per genetic ancestry group, and FAF95 later);
4. if no match is found, checks gnomAD's sequencing coverage at the position to decide whether the absence is
   reliable.

The result of every check is recorded (database, query, normalised variant, outcome) and shown in the report.

Status values (``population_check['status']``):
  found                    gnomAD frequency returned by Ensembl VEP
  found_after_matching     not linked by VEP, but found in gnomAD by sequence-equivalent matching
  absent_covered           not in gnomAD and the position is adequately covered      -> PM2 can be applied
  absent_low_coverage      not in gnomAD, but coverage is limited                    -> PM2 needs review
  absent_coverage_unknown  not in gnomAD; coverage could not be assessed             -> PM2 with a warning
  not_verified             the check could not be run (position or reference unavailable, API error)
"""
from __future__ import annotations

import urllib.parse

WINDOW = 100                     # bases of reference on each side of the variant
COVERAGE_MIN_OVER20 = 0.5        # fraction of gnomAD samples with >= 20x depth needed in exomes or genomes
DATABASE = "gnomAD v4 (dataset gnomad_r4, GRCh38) via the gnomAD GraphQL API"
SEQ_URL = "https://rest.ensembl.org/sequence/region/human"
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

VARIANTS_QUERY = ('r{i}: region(chrom: "{c}", start: {a}, stop: {b}, reference_genome: GRCh38) '
                  '{{ variants(dataset: gnomad_r4) {{ variant_id pos ref alt '
                  'exome {{ ac an filters populations {{ id ac an }} }} '
                  'genome {{ ac an filters populations {{ id ac an }} }} }} }}')
VARIANTS_QUERY_NOFILTERS = VARIANTS_QUERY.replace(" filters", "")
_filters_supported = [True]       # set to False if the gnomAD API rejects the 'filters' field
_errors = {}                      # region key -> error text from the last fetch_region_variants() call
COVERAGE_QUERY = ('c{i}: region(chrom: "{c}", start: {a}, stop: {b}, reference_genome: GRCh38) '
                  '{{ coverage(dataset: gnomad_r4) {{ exome {{ pos mean over_20 }} genome {{ pos mean over_20 }} }} }}')


def revcomp(s):
    return "".join(_COMP.get(b, "N") for b in reversed(s.upper()))


def plus_strand_alleles(allele_string, strand):
    """VEP allele_string ('T/-', '-/AG', 'CT/GA'), given on the input strand -> (ref, alt) on the plus strand."""
    al = (allele_string or "").split("/")
    if len(al) != 2:
        return None
    ref, alt = [("" if a == "-" else a.upper()) for a in al]
    if strand == -1:
        ref, alt = revcomp(ref), revcomp(alt)
    return ref, alt


def haplotype(window, wstart, pos, ref, alt):
    """Apply a change (1-based pos, ref replaced by alt) to a reference window starting at wstart.
    Returns the new sequence, or None if ref does not match the window or falls outside it."""
    i = pos - wstart
    if i < 0 or i + len(ref) > len(window):
        return None
    if window[i:i + len(ref)].upper() != ref.upper():
        return None
    return window[:i].upper() + alt.upper() + window[i + len(ref):].upper()


def patient_change(loc_start, loc_end, ref, alt):
    """VEP coordinates -> (pos, ref, alt) for haplotype(): VEP gives insertions as start = end + 1."""
    if not ref:                       # insertion between loc_end and loc_start
        return loc_start, "", alt
    return loc_start, ref, alt


def trimmed(pos, ref, alt):
    """Shortest description (common prefix/suffix removed) - used only to report the normalised form."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def left_normalised(window, wstart, pos, ref, alt):
    """Left-aligned, trimmed VCF-style description (with an anchor base for insertions/deletions), as gnomAD
    writes variants: '12-102840479-GA-G'. Returns (pos, ref, alt) or None."""
    pos, ref, alt = trimmed(pos, ref, alt)
    i = pos - wstart
    if ref and alt:                   # substitution / delins: nothing to shift
        return pos, ref, alt
    seq = ref or alt                  # the inserted or deleted bases
    # shift left while the base before the event equals the last base of the event
    while i - 1 >= 0 and window[i - 1].upper() == seq[-1]:
        seq = seq[-1] + seq[:-1]
        i -= 1
    if i - 1 < 0:
        return None
    anchor = window[i - 1].upper()
    p = wstart + i - 1
    return (p, anchor + seq, anchor) if ref else (p, anchor, anchor + seq)


def _http():
    from .online import http   # imported here so tests can patch online.http
    return http


def fetch_windows(locs):
    """{key: (chrom, start, end)} -> {key: (window_start, sequence)} from the Ensembl REST API (batches of 50)."""
    http = _http()
    req = {}
    for k, (c, s, e) in locs.items():
        a, b = min(s, e) - WINDOW, max(s, e) + WINDOW
        req[k] = (c, a, b)
    out = {}
    keys = list(req)
    for i in range(0, len(keys), 50):
        chunk = keys[i:i + 50]
        regions = [f"{req[k][0]}:{req[k][1]}..{req[k][2]}:1" for k in chunk]
        js = http(SEQ_URL + "?" + urllib.parse.urlencode({"content-type": "application/json"}),
                  data={"regions": regions}, timeout=60) or []
        by_q = {}
        for r in js:
            q = str(r.get("query") or "")
            if r.get("seq"):
                by_q[q] = r["seq"]
        for k, rg in zip(chunk, regions):
            seq = by_q.get(rg) or by_q.get(rg.rsplit(":", 1)[0])
            if seq:
                out[k] = (req[k][1], seq)
    return out


def _gql(query):
    from .online import GNOMAD, OnlineError
    js = _http()(GNOMAD, data={"query": query}, timeout=90) or {}
    if js.get("errors") and not js.get("data"):
        raise OnlineError("gnomAD API: " + "; ".join(str(e.get("message")) for e in js["errors"][:2]))
    return js.get("data") or {}, js.get("errors") or []


def fetch_region_variants(regions):
    """{key: (chrom, start, stop)} -> {key: [variant dicts]} (batches of 10 region queries per request; a refused
    batch is retried region by region). Keys that failed are missing and their error is in _errors."""
    out = {}
    _errors.clear()
    keys = list(regions)
    for i in range(0, len(keys), 10):
        chunk = keys[i:i + 10]
        def _run(keys):
            q = "{ " + " ".join((VARIANTS_QUERY if _filters_supported[0] else VARIANTS_QUERY_NOFILTERS)
                                .format(i=j, c=regions[k][0], a=regions[k][1], b=regions[k][2])
                                for j, k in enumerate(keys)) + " }"
            return _gql(q)[0]
        try:
            data = _run(chunk)
        except Exception as e:  # noqa: BLE001
            if _filters_supported[0] and "filters" in str(e) and "Bad Request" not in str(e):
                _filters_supported[0] = False      # older API: query again without quality filters
            # 1.0.4: the gnomAD API can refuse a multi-region query (HTTP 400, query too large); ask region by
            # region so one refusal does not leave every variant in the batch unverified
            data = {}
            for j, k in enumerate(chunk):
                try:
                    d1 = _run([k])
                except Exception as e1:  # noqa: BLE001
                    _errors[k] = str(e1)
                    continue
                if d1.get("r0") is not None:
                    data[f"r{j}"] = d1["r0"]
        for j, k in enumerate(chunk):
            r = data.get(f"r{j}")
            if r is not None:
                out[k] = r.get("variants") or []
    return out


def fetch_coverage(regions):
    """{key: (chrom, start, stop)} -> {key: {'exome': over_20 or None, 'genome': over_20 or None}}; keys whose
    coverage could not be retrieved are missing. Never raises for schema problems (coverage is optional)."""
    out = {}
    keys = list(regions)
    for i in range(0, len(keys), 10):
        chunk = keys[i:i + 10]
        def _run(keys):
            q = "{ " + " ".join(COVERAGE_QUERY.format(i=j, c=regions[k][0], a=regions[k][1], b=regions[k][2])
                                for j, k in enumerate(keys)) + " }"
            return _gql(q)[0]
        try:
            data = _run(chunk)
        except Exception:  # noqa: BLE001 - refused batch: ask region by region (coverage stays optional)
            data = {}
            for j, k in enumerate(chunk):
                try:
                    d1 = _run([k])
                except Exception:  # noqa: BLE001
                    continue
                if d1.get("c0") is not None:
                    data[f"c{j}"] = d1["c0"]
        for j, k in enumerate(chunk):
            r = (data.get(f"c{j}") or {}).get("coverage")
            if not r:
                continue
            cov = {}
            for ds in ("exome", "genome"):
                rows = r.get(ds) or []
                vals = [float(x["over_20"]) for x in rows if x.get("over_20") is not None]
                cov[ds] = min(vals) if vals else None
            if cov.get("exome") is not None or cov.get("genome") is not None:
                out[k] = cov
    return out


def failed_filters(var):
    """{'exome': [...], 'genome': [...]} for the gnomAD datasets in which this call failed gnomAD quality filters
    (non-empty 'filters', e.g. AC0, AS_VQSR, InbreedingCoeff); PASS datasets are not listed."""
    return {ds: list((var.get(ds) or {}).get("filters") or [])
            for ds in ("exome", "genome") if (var.get(ds) or {}).get("filters")}


def frequencies(var, groups):
    """gnomAD region variant -> fields in the same form parse_vep_record() produces. Datasets in which the call
    failed gnomAD quality filters are left out (their frequencies are not reliable)."""
    afs, pops = {}, {}
    bad = failed_filters(var)
    for ds, key in (("exome", "gnomade"), ("genome", "gnomadg")):
        d = var.get(ds) or {}
        if ds in bad:
            continue
        if d.get("an"):
            afs[key] = float(d.get("ac") or 0) / float(d["an"])
        for p in d.get("populations") or []:
            pid = str(p.get("id") or "")
            if pid in groups and p.get("an"):
                pops[f"{key}_{pid}"] = float(p.get("ac") or 0) / float(p["an"])
    return afs, pops


def verify(res, log_sources=None):
    """Check every VEP result without a gnomAD frequency. Updates the result dicts in place with either gnomAD
    frequencies (match found) or a population_check record explaining why the variant counts as absent."""
    from .online import GRPMAX_GROUPS, grpmax
    todo = {}
    for h, r in res.items():
        if "af" in r:
            r["population_check"] = {"status": "found", "database": "gnomAD v4 (Ensembl VEP co-located variants)",
                                     "query": h, "result": "frequency returned by Ensembl VEP"}
            continue
        loc, end = r.get("_loc"), r.get("_end")
        if not loc or end is None:
            r["population_check"] = {"status": "not_verified", "database": DATABASE, "query": h,
                                     "result": "genomic position not available from Ensembl VEP"}
            continue
        al = plus_strand_alleles(loc[2], loc[3])
        if al is None:
            r["population_check"] = {"status": "not_verified", "database": DATABASE, "query": h,
                                     "result": f"alleles not interpretable ({loc[2]})"}
            continue
        todo[h] = (str(loc[0]), int(loc[1]), int(end), al[0], al[1])
    if not todo:
        return
    try:
        wins = fetch_windows({h: (c, s, e) for h, (c, s, e, _, _) in todo.items()})
    except Exception as e:  # noqa: BLE001
        wins = {}
        err = str(e)
    else:
        err = ""
    regions, norm = {}, {}
    for h, (c, s, e, ref, alt) in todo.items():
        if h not in wins:
            res[h]["population_check"] = {"status": "not_verified", "database": DATABASE, "query": h,
                                          "result": "reference sequence not available" + (f" ({err})" if err else "")}
            continue
        ws, w = wins[h]
        pos, rr, aa = patient_change(s, e, ref, alt)
        hap = haplotype(w, ws, pos, rr, aa)
        if hap is None:
            res[h]["population_check"] = {"status": "not_verified", "database": DATABASE, "query": h,
                                          "result": "reference base(s) do not match GRCh38 at this position"}
            continue
        ln = left_normalised(w, ws, pos, rr, aa)
        norm[h] = (ws, w, hap, f"{c}-{ln[0]}-{ln[1]}-{ln[2]}" if ln else f"{c}-{pos}-{rr or '-'}-{aa or '-'}")
        regions[h] = (c, ws, ws + len(w) - 1)
    if not regions:
        return
    try:
        found = fetch_region_variants(regions)
    except Exception as e:  # noqa: BLE001
        for h in regions:
            res[h]["population_check"] = {"status": "not_verified", "database": DATABASE, "query": norm[h][3],
                                          "result": f"gnomAD query failed ({e})"}
        return
    absent = {}
    for h, rg in regions.items():
        ws, w, hap, nid = norm[h]
        query = f"gnomAD region {rg[0]}:{rg[1]}-{rg[2]}; normalised variant {nid}"
        if h not in found:
            why = _errors.get(h)
            res[h]["population_check"] = {"status": "not_verified", "database": DATABASE, "query": query,
                                          "normalised": nid,
                                          "result": f"gnomAD query failed ({why})" if why
                                          else "gnomAD returned no data for the region"}
            continue
        match = None
        for gv in found[h]:
            gh = haplotype(w, ws, int(gv.get("pos") or 0), str(gv.get("ref") or ""), str(gv.get("alt") or ""))
            if gh is not None and gh == hap:
                match = gv
                break
        if match:
            afs, pops = frequencies(match, GRPMAX_GROUPS)
            bad = failed_filters(match)
            r = res[h]
            r["gnomad_id"] = match.get("variant_id")
            qc = "; ".join(f"{ds}: {', '.join(f)}" for ds, f in bad.items())
            if bad and not (afs or pops) and all("AC0" in f for f in bad.values()):
                # AC0 = no high-quality genotype carries the allele in that dataset: gnomAD lists the site, but the
                # variant is not detected -> treat as absent and let coverage decide (as for any absence)
                absent[h] = rg
                r["population_check"] = {"status": "absent_coverage_unknown", "database": DATABASE, "query": query,
                                         "normalised": nid,
                                         "result": f"not detected in gnomAD: listed only as {match.get('variant_id')} "
                                                   f"with no high-quality allele ({qc})"}
                continue
            if bad and not (afs or pops):
                # present in gnomAD only as calls that failed quality filters: the frequency is not used and the
                # variant is not treated as absent either - a person must look at it (PM2 Needs review)
                r["population_check"] = {"status": "found_failed_qc", "database": DATABASE, "query": query,
                                         "normalised": nid,
                                         "result": f"matched gnomAD variant {match.get('variant_id')}, but the call "
                                                   f"failed gnomAD quality filters ({qc}); frequency not used"}
                continue
            if afs or pops:
                r["af"] = max(list(afs.values()) or [0.0])
                r["af_detail"] = afs
                if pops:
                    r["af_pops"] = pops
                    g, grp, ds = grpmax(pops)
                    if g is not None:
                        r["grpmax_af"], r["grpmax_group"], r["grpmax_dataset"] = g, grp, ds
            r["population_check"] = {"status": "found_after_matching", "database": DATABASE, "query": query,
                                     "normalised": nid, "result": f"matched gnomAD variant {match.get('variant_id')} "
                                                                  "(same sequence change, written differently)"
                                     + (f"; failed quality filters in {qc}, so only the passing dataset is used"
                                        if bad else "")}
        else:
            absent[h] = rg
            res[h]["population_check"] = {"status": "absent_coverage_unknown", "database": DATABASE, "query": query,
                                          "normalised": nid, "result": "not detected in gnomAD"}
    if absent:
        cov_regions = {}
        for h, (c, a, b) in absent.items():
            s, e = todo[h][1], todo[h][2]
            cov_regions[h] = (c, min(s, e), max(s, e))
        cov = fetch_coverage(cov_regions)
        for h in absent:
            pc = res[h]["population_check"]
            if h not in cov:
                pc["coverage"] = "not available"
                continue
            c = cov[h]
            best = max(x for x in (c.get("exome"), c.get("genome")) if x is not None)
            pc["coverage"] = ", ".join(f"{ds} {100 * c[ds]:.0f}% of samples >=20x" for ds in ("exome", "genome")
                                       if c.get(ds) is not None)
            pc["status"] = "absent_covered" if best >= COVERAGE_MIN_OVER20 else "absent_low_coverage"
    if log_sources is not None:
        n = {}
        for r in res.values():
            st = (r.get("population_check") or {}).get("status")
            n[st] = n.get(st, 0) + 1
        log_sources.append("gnomAD absence check: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items()) if k))

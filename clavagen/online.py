"""Automatic online annotation (standard library only).

Sources (all public, no API key):
* NCBI ClinVar (E-utilities)   - known pathogenic / likely pathogenic variants, MANE/RefSeq transcript
* NCBI Nucleotide (E-utilities) - RefSeq transcript sequence, CDS and exon structure
* UniProt REST                 - protein domains, function, disease associations (MIM)
* gnomAD GraphQL               - gene constraint (LOEUF, missense Z)
* Ensembl VEP REST             - per-variant gnomAD allele frequencies, REVEL, SpliceAI, AlphaMissense

Every response is cached in ~/.clavagen/cache (default 30 days) so analyses are
reproducible and work offline after the first lookup. All failures are non-fatal:
the run continues with whatever annotation is available, and the reasons are reported.
Data sent: gene symbols, transcript accessions and variant HGVS strings only - never
patient identifiers or full patient sequences.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

from . import __version__
from .genetic_code import AA1

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
GNOMAD = "https://gnomad.broadinstitute.org/api"
VEP = "https://rest.ensembl.org/vep/human/hgvs"
from .paths import app_path  # noqa: E402
CACHE_DIR = app_path("cache")
CACHE_DAYS = 30
UA = f"CLAVAGEN/{__version__} (clinical decision support; python-urllib)"

_last_ncbi = [0.0]
_last_gnomad = [0.0]
_dead_hosts = {}  # host -> reason; hosts that could not be reached in this session
_SSL = [None]


def ssl_context():
    """TLS context that also works with python.org macOS builds (which ship without CA
    certificates): certifi if installed, else the system bundle."""
    if _SSL[0] is not None:
        return _SSL[0]
    import ssl
    import sys
    ctx = None
    try:
        import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except Exception:
        ctx = ssl.create_default_context()
        for bundle in ("/etc/ssl/cert.pem", "/usr/local/etc/openssl/cert.pem", "/opt/homebrew/etc/openssl@3/cert.pem",
                       "/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt"):
            if os.path.isfile(bundle):
                try:
                    ctx.load_verify_locations(bundle)
                except Exception:
                    pass
        if sys.platform.startswith("win"):
            try:
                ctx.load_default_certs()
            except Exception:
                pass
    _SSL[0] = ctx
    return ctx


def explain_error(e):
    """Turn a network exception into an actionable message for clinicians."""
    import socket
    import ssl
    txt = str(e)
    reason = getattr(e, "reason", None)
    if isinstance(e, ssl.SSLError) or isinstance(reason, ssl.SSLError) or "CERTIFICATE_VERIFY_FAILED" in txt:
        return ("secure connection failed (SSL certificate check). On macOS open Applications > Python 3.x > "
                "'Install Certificates.command', or start CLAVAGEN with its start file (it installs certificates).")
    if isinstance(e, urllib.error.HTTPError):
        return f"server answered HTTP {e.code} ({e.reason})"
    if isinstance(reason, socket.gaierror) or "Name or service not known" in txt or "nodename nor servname" in txt:
        return "no internet connection (server name could not be resolved)"
    if isinstance(e, (socket.timeout, TimeoutError)) or "timed out" in txt:
        return "connection timed out (slow network, firewall or proxy)"
    if "403" in txt or "Forbidden" in txt or "Tunnel connection failed" in txt:
        return "blocked by a firewall/proxy (institutional network?)"
    return txt


class OnlineError(Exception):
    pass


# ------------------------------------------------------------------ http
def _cache_path(key):
    return os.path.join(CACHE_DIR, hashlib.sha256(key.encode()).hexdigest()[:32] + ".json")


def http(url, data=None, headers=None, timeout=30, use_cache=True, kind="json"):
    """GET/POST with on-disk cache. Returns parsed JSON (kind='json') or text."""
    key = url + "|" + (json.dumps(data, sort_keys=True) if data is not None else "")
    cp = _cache_path(key)
    if use_cache and os.path.isfile(cp) and (time.time() - os.path.getmtime(cp)) < CACHE_DAYS * 86400:
        with open(cp) as fh:
            return json.load(fh)["body"]
    host = urllib.parse.urlparse(url).netloc
    if host in _dead_hosts:
        raise OnlineError(f"{host}: {_dead_hosts[host]}")
    if url.startswith(EUTILS):  # NCBI asks for <= 3 requests/second without an API key
        wait = 0.35 - (time.time() - _last_ncbi[0])
        if wait > 0:
            time.sleep(wait)
        _last_ncbi[0] = time.time()
    if url.startswith(GNOMAD):  # the gnomAD API is rate-limited: space requests out
        wait = 1.0 - (time.time() - _last_gnomad[0])
        if wait > 0:
            time.sleep(wait)
        _last_gnomad[0] = time.time()
    hdr = {"User-Agent": UA, "Accept": "application/json" if kind == "json" else "*/*"}
    hdr.update(headers or {})
    body = None
    if data is not None:
        body = json.dumps(data).encode()
        hdr["Content-Type"] = "application/json"
    last = None
    # 1.0.4: gnomAD limits request rates (HTTP 429); give it more, longer pauses (10, 20, 30, 40 s) before giving up
    tries = 5 if url.startswith(GNOMAD) else 3
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, data=body, headers=hdr)
            with urllib.request.urlopen(req, timeout=timeout, context=ssl_context()) as r:
                raw = r.read().decode("utf-8", errors="replace")
            out = json.loads(raw) if kind == "json" else raw
            if use_cache:
                os.makedirs(CACHE_DIR, exist_ok=True)
                with open(cp, "w") as fh:
                    json.dump({"url": url, "retrieved": _dt.datetime.now().isoformat(timespec="seconds"),
                               "body": out}, fh)
            return out
        except urllib.error.HTTPError as e:
            last = e
            if e.code in (429, 500, 502, 503, 504):
                time.sleep((10.0 if url.startswith(GNOMAD) and e.code == 429 else 1.5) * (attempt + 1))
                continue
            break
        except (urllib.error.URLError, OSError) as e:  # network down, DNS, SSL, proxy refusal, timeout
            last = e
            msg = explain_error(e)
            if "SSL" in msg or "internet" in msg or attempt == 1:
                _dead_hosts[host] = msg
                break
            time.sleep(1.0)
        except Exception as e:  # bad JSON etc.
            last = e
            break
    raise OnlineError(f"{host}: {explain_error(last) if last else 'unknown error'}")


def _q(params):
    return urllib.parse.urlencode(params)


# ------------------------------------------------------------------ ClinVar
_TITLE = re.compile(r"^(?P<tx>N[MR]_\d+(?:\.\d+)?)\((?P<gene>[A-Za-z0-9\-]+)\):(?P<c>c\.[^\s]+)(?:\s+\((?P<p>p\.[^)]+)\))?")


REVIEW_STARS = [("practice guideline", 4), ("expert panel", 3), ("multiple submitters", 2),
                ("conflicting", 1), ("single submitter", 1), ("criteria provided", 1),
                ("no assertion", 0), ("no classification", 0)]


def review_stars(status):
    st = (status or "").lower()
    for key, n in REVIEW_STARS:
        if key in st:
            return n
    return 0


def _classification(doc):
    for k in ("germline_classification", "clinical_significance"):
        v = doc.get(k)
        if isinstance(v, dict) and v.get("description"):
            return v.get("description"), v.get("review_status", "")
    return "", ""


def _traits(doc):
    names = []
    for k in ("germline_classification", "clinical_significance"):
        v = doc.get(k)
        if isinstance(v, dict):
            for t in v.get("trait_set") or []:
                n = t.get("trait_name") if isinstance(t, dict) else None
                if n and n not in names:
                    names.append(n)
    for t in doc.get("trait_set") or []:
        n = t.get("trait_name") if isinstance(t, dict) else None
        if n and n not in names:
            names.append(n)
    return [n for n in names if n.lower() not in ("not provided", "not specified")]


def parse_clinvar_summary(result, gene):
    """Convert an esummary 'result' block to known_variants entries (P/LP only)."""
    out = []
    for uid in result.get("uids", []):
        doc = result.get(uid) or {}
        title = doc.get("title", "")
        m = _TITLE.match(title)
        if not m or m.group("gene").upper() != gene.upper():
            continue
        cls, rev = _classification(doc)
        cl = cls.lower()
        if not (cl.startswith("pathogenic") or cl.startswith("likely pathogenic")):
            continue
        if "conflicting" in cl:
            continue
        p = m.group("p") or doc.get("protein_change") or ""
        if p and not p.startswith("p."):
            p = _one_letter_to_hgvs(p)
        out.append({"hgvs_c": m.group("c"), "hgvs_p": p, "transcript": m.group("tx"),
                    "classification": cls, "review_status": rev, "stars": review_stars(rev),
                    "conditions": _traits(doc),
                    "source": f"ClinVar VCV{int(uid):09d}" if str(uid).isdigit() else "ClinVar"})
    return out


def _one_letter_to_hgvs(pc):
    # ClinVar 'protein_change' like "E7V" (may be comma-separated list)
    pc = pc.split(",")[0].strip()
    m = re.match(r"^([A-Z])(\d+)([A-Z*])$", pc)
    if not m:
        return ""
    from .genetic_code import AA3
    return f"p.{AA3.get(m.group(1))}{m.group(2)}{AA3.get(m.group(3), 'Ter')}"


def fetch_clinvar(gene, max_records=3000, log=None):
    log = log or (lambda *_: None)
    term = f'{gene}[gene] AND ("clinsig pathogenic"[Properties] OR "clinsig likely pathogenic"[Properties])'
    r = http(EUTILS + "esearch.fcgi?" + _q({"db": "clinvar", "term": term, "retmax": max_records,
                                             "retmode": "json"}))
    ids = r.get("esearchresult", {}).get("idlist", [])
    if not ids:  # fall back to all records for the gene, filtered locally
        r = http(EUTILS + "esearch.fcgi?" + _q({"db": "clinvar", "term": f"{gene}[gene]", "retmax": max_records,
                                                 "retmode": "json"}))
        ids = r.get("esearchresult", {}).get("idlist", [])
    log(f"ClinVar: {len(ids)} records for {gene}")
    out = []
    for i in range(0, len(ids), 200):
        s = http(EUTILS + "esummary.fcgi?" + _q({"db": "clinvar", "id": ",".join(ids[i:i + 200]),
                                                  "retmode": "json"}))
        out += parse_clinvar_summary(s.get("result", {}), gene)
    # de-duplicate on c.
    seen, uniq = set(), []
    for kv in out:
        if kv["hgvs_c"] not in seen:
            seen.add(kv["hgvs_c"])
            uniq.append(kv)
    return uniq


# ------------------------------------------------------------------ RefSeq
def parse_genbank(text):
    """Minimal GenBank parser: sequence, gene, CDS span, protein_id, exon spans."""
    acc = re.search(r"^VERSION\s+(\S+)", text, re.M)
    seq_part = text.split("\nORIGIN", 1)[1] if "\nORIGIN" in text else ""
    seq = re.sub(r"[^acgtnACGTN]", "", seq_part.split("//")[0]).upper()
    feats = text.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0] if "\nFEATURES" in text else ""
    cds = re.search(r"^\s{5}CDS\s+(?:join\()?<?(\d+)\.\.>?(\d+)", feats, re.M)
    exons = [(int(a), int(b)) for a, b in re.findall(r"^\s{5}exon\s+<?(\d+)\.\.>?(\d+)", feats, re.M)]
    gene = re.search(r'/gene="([^"]+)"', feats)
    prot = re.search(r'/protein_id="([^"]+)"', feats)
    out = {"transcript": acc.group(1) if acc else None, "seq": seq, "gene": gene.group(1) if gene else None,
           "protein_id": prot.group(1) if prot else None}
    if cds:
        cs, ce = int(cds.group(1)), int(cds.group(2))
        out["cds"] = [cs, ce]
        # exon junctions in c. coordinates (last base of each exon except the last)
        out["exon_boundaries_c"] = [e - cs + 1 for _, e in exons[:-1] if cs <= e < ce]
        out["n_exons"] = len(exons)
    return out


def fetch_protein_record(accession):
    """NP_ protein record -> {gene, transcript (coded_by NM_), protein_id, seq}."""
    txt = http(EUTILS + "efetch.fcgi?" + _q({"db": "protein", "id": accession, "rettype": "gp",
                                              "retmode": "text"}), kind="text")
    if "LOCUS" not in txt:
        raise OnlineError(f"RefSeq protein {accession} not found")
    gene = re.search(r'/gene="([^"]+)"', txt)
    coded = re.search(r'/coded_by="(?:complement\()?(N[MR]_\d+\.\d+)', txt)
    ver = re.search(r"^VERSION\s+(\S+)", txt, re.M)
    seq_part = txt.split("\nORIGIN", 1)[1].split("//")[0] if "\nORIGIN" in txt else ""
    return {"gene": gene.group(1) if gene else None, "transcript": coded.group(1) if coded else None,
            "protein_id": ver.group(1) if ver else accession,
            "seq": re.sub(r"[^A-Za-z]", "", seq_part).upper()}


def fetch_refseq(accession):
    txt = http(EUTILS + "efetch.fcgi?" + _q({"db": "nuccore", "id": accession, "rettype": "gb",
                                              "retmode": "text"}), kind="text")
    if "LOCUS" not in txt:
        raise OnlineError(f"RefSeq record {accession} not found")
    return parse_genbank(txt)


# ------------------------------------------------------------------ UniProt
def parse_uniprot(js):
    res = (js or {}).get("results") or []
    if not res:
        return {}
    e = res[0]
    out = {"uniprot": e.get("primaryAccession"), "domains": [], "diseases": [], "function": "",
           "critical_sites": []}
    for f in e.get("features", []):
        t = f.get("type", "")
        loc = f.get("location", {})
        s = (loc.get("start") or {}).get("value")
        en = (loc.get("end") or {}).get("value")
        if s is None or en is None:
            continue
        if t in ("Domain", "Zinc finger", "DNA binding", "Repeat", "Motif", "Region", "Transmembrane"):
            if t == "Region" and "disordered" in (f.get("description") or "").lower():
                continue
            out["domains"].append({"name": f.get("description") or t, "start": int(s), "end": int(en),
                                   "critical": False, "type": t, "source": "UniProt"})
        elif t in ("Active site", "Binding site", "Site", "Metal binding"):
            out["critical_sites"] += list(range(int(s), int(en) + 1))
    for c in e.get("comments", []):
        ct = c.get("commentType")
        if ct == "FUNCTION" and c.get("texts"):
            out["function"] = c["texts"][0].get("value", "")
        if ct == "DISEASE" and c.get("disease"):
            d = c["disease"]
            desc = d.get("description", "")
            low = desc.lower()
            modes = []
            for key, code in (("autosomal dominant", "AD"), ("autosomal recessive", "AR"),
                              ("x-linked dominant", "XLD"), ("x-linked recessive", "XLR")):
                if key in low:
                    modes.append(code)
            if not any(m.startswith("XL") for m in modes) and "x-linked" in low:
                modes.append("XL")
            inh = "/".join(modes)
            xref = d.get("diseaseCrossReference") or {}
            out["diseases"].append({"name": d.get("diseaseId", ""), "mim": xref.get("id", "") if xref.get("database") == "MIM" else "",
                                    "inheritance": inh, "summary": desc, "features": [], "source": "UniProt"})
    return out


def fetch_uniprot(gene):
    q = f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true"
    js = http(UNIPROT + "?" + _q({"query": q, "format": "json", "size": 1}))
    return parse_uniprot(js)


# ------------------------------------------------------------------ gnomAD
def fetch_gnomad_constraint(gene):
    q = ("query($g:String!){gene(gene_symbol:$g, reference_genome:GRCh38){symbol "
         "gnomad_constraint{oe_lof_upper mis_z}}}")
    js = http(GNOMAD, data={"query": q, "variables": {"g": gene}})
    g = ((js or {}).get("data") or {}).get("gene") or {}
    c = g.get("gnomad_constraint") or {}
    return {"loeuf": c.get("oe_lof_upper"), "mis_z": c.get("mis_z")}


# ------------------------------------------------------------------ VEP
def _walk(o):
    if isinstance(o, dict):
        for k, v in o.items():
            yield k, v
            yield from _walk(v)
    elif isinstance(o, list):
        for v in o:
            yield from _walk(v)


# gnomAD v4 genetic ancestry groups. grpmax (the "popmax" of earlier releases) is taken over the non-bottlenecked
# groups only; Amish, Ashkenazi Jewish, Finnish, Middle Eastern and "remaining" are excluded (gnomAD definition,
# used by ClinGen SVI for BA1/BS1).
GRPMAX_GROUPS = ("afr", "amr", "eas", "nfe", "sas")
GROUP_NAMES = {"afr": "African/African American", "amr": "Admixed American", "eas": "East Asian",
               "nfe": "non-Finnish European", "sas": "South Asian", "asj": "Ashkenazi Jewish", "fin": "Finnish",
               "mid": "Middle Eastern", "ami": "Amish", "oth": "remaining", "remaining": "remaining"}
_POPKEY = re.compile(r"^(gnomad[eg])_([a-z]+)$")


def grpmax(pops):
    """{'gnomade_nfe': 0.01, ...} -> (af, 'nfe', 'exomes') over the non-bottlenecked groups, or (None, '', '')."""
    best = (None, "", "")
    for k, v in (pops or {}).items():
        m = _POPKEY.match(k)
        if m and m.group(2) in GRPMAX_GROUPS and (best[0] is None or v > best[0]):
            best = (v, m.group(2), "exomes" if m.group(1) == "gnomade" else "genomes")
    return best


def parse_vep_record(rec, alt=None, transcript=None):
    """Extract gnomAD AF (overall and per genetic ancestry group), ClinVar significance and predictor scores
    from one VEP result."""
    out = {}
    afs = {}
    pops = {}
    for cv in rec.get("colocated_variants", []) or []:
        freqs = cv.get("frequencies") or {}
        alleles = [alt] if alt and alt in freqs else list(freqs)
        for al in alleles:
            for k, v in (freqs.get(al) or {}).items():
                if not isinstance(v, (int, float)):
                    continue
                if k in ("gnomade", "gnomadg", "gnomad"):
                    afs[k] = max(afs.get(k, 0), float(v))
                elif _POPKEY.match(k):
                    pops[k] = max(pops.get(k, 0), float(v))
        if cv.get("clin_sig"):
            out["clinvar_vep"] = ",".join(cv["clin_sig"])
        if cv.get("id", "").startswith("rs"):
            out["rsid"] = cv["id"]
    if afs or pops:
        out["af"] = max(list(afs.values()) or [0.0])
        out["af_detail"] = afs
    if pops:
        out["af_pops"] = pops
        g, grp, ds = grpmax(pops)
        if g is not None:
            out["grpmax_af"], out["grpmax_group"], out["grpmax_dataset"] = g, grp, ds
    if rec.get("seq_region_name") and rec.get("start") is not None:
        out["_loc"] = (str(rec["seq_region_name"]), int(rec["start"]), str(rec.get("allele_string", "")),
                       int(rec.get("strand") or 1))
        if rec.get("end") is not None:
            out["_end"] = int(rec["end"])
    tcs = rec.get("transcript_consequences", []) or []
    if transcript:
        base = transcript.split(".")[0]
        sel = [t for t in tcs if str(t.get("transcript_id", "")).split(".")[0] == base]
        tcs = sel or tcs
    revel = spl = am = None
    for k, v in _walk(tcs):
        lk = k.lower()
        if lk in ("revel", "revel_score") and isinstance(v, (int, float, str)):
            try:
                revel = max(revel or 0, float(v))
            except ValueError:
                pass
        elif lk == "am_pathogenicity":
            try:
                am = max(am or 0, float(v))
            except (TypeError, ValueError):
                pass
        elif lk.startswith("spliceai_pred_ds") or lk in ("ds_ag", "ds_al", "ds_dg", "ds_dl"):
            try:
                spl = max(spl or 0, float(v))
            except (TypeError, ValueError):
                pass
    if revel is not None:
        out["REVEL"] = revel
    if spl is not None:
        out["SpliceAI"] = spl
    if am is not None:
        out["AlphaMissense"] = am
    return out


def _vep_post(chunk):
    return http(VEP + "?" + _q({"refseq": 1, "REVEL": 1, "SpliceAI": 1, "AlphaMissense": 1,
                                "content-type": "application/json"}),
                data={"hgvs_notations": chunk}, timeout=60)


_CODING_C = re.compile(r"^c\.\d+([+-]\d+)?(_\d+([+-]\d+)?)?[A-Za-z]")


def transcript_mapping(accession):
    """How to look up variants of an older RefSeq transcript version in Ensembl VEP.

    VEP (and so gnomAD frequencies and in-silico scores) only knows current RefSeq versions; an HGVS
    on e.g. NM_000257.3 is rejected. c. coordinates are counted from the CDS start, so coding
    positions carry over unchanged when the coding sequence has the same length (no indel between
    versions). Positions where the reference base changed are not carried over, and intronic
    positions only when both versions have the same, annotated exon boundaries.
    Returns {"acc", "note", "diff" (set of c. positions), "exons_ok"}.
    """
    out = {"acc": accession, "note": None, "diff": set(), "exons_ok": True, "utr5": 0, "utr3": 0}
    if not accession or "." not in accession:
        return out
    try:
        new = fetch_refseq(accession.split(".")[0])
    except OnlineError as e:
        out["note"] = f"could not check for a newer version of {accession} ({e})"
        return out
    cur = new.get("transcript")
    if not cur or cur == accession:
        return out
    try:
        old = fetch_refseq(accession)
    except OnlineError as e:
        out["note"] = f"could not compare {accession} with {cur} ({e})"
        return out

    def cds(r):
        return r["seq"][r["cds"][0] - 1:r["cds"][1]] if r.get("cds") else ""
    co, cn = cds(old), cds(new)
    if not co or len(co) != len(cn):
        out["note"] = (f"{accession} differs from the current version {cur} in its coding sequence length; "
                       f"population and in-silico lookups may return nothing")
        return out
    out["diff"] = {i + 1 for i, (x, y) in enumerate(zip(co, cn)) if x != y}
    eo, en = old.get("exon_boundaries_c"), new.get("exon_boundaries_c")
    out["exons_ok"] = bool(eo) and eo == en
    # UTR positions carry over as far as the UTR sequences are shared next to the CDS
    u5o, u5n = old["seq"][:old["cds"][0] - 1], new["seq"][:new["cds"][0] - 1]
    u3o, u3n = old["seq"][old["cds"][1]:], new["seq"][new["cds"][1]:]
    n5 = 0
    while n5 < min(len(u5o), len(u5n)) and u5o[-1 - n5] == u5n[-1 - n5]:
        n5 += 1
    n3 = 0
    while n3 < min(len(u3o), len(u3n)) and u3o[n3] == u3n[n3]:
        n3 += 1
    out["utr5"], out["utr3"] = n5, n3
    out["acc"] = cur
    extra = ""
    if out["diff"]:
        extra += f"; {len(out['diff'])} reference base(s) differ (" + ", ".join(
            f"c.{i}" for i in sorted(out["diff"])[:5]) + "), variants there keep the old version"
    if not out["exons_ok"]:
        extra += "; exon boundaries not comparable, so intronic variants keep the old version"
    out["note"] = (f"{accession} is not the current RefSeq version; population and in-silico data were looked "
                   f"up on {cur} (same coding sequence length, same c. numbering{extra})")
    return out


def current_transcript_version(accession, log=None):
    """(accession_to_use, note) - see transcript_mapping()."""
    m = transcript_mapping(accession)
    return m["acc"], m["note"]


def mappable(c, m):
    """Can c. description c be looked up on the current version described by mapping m?"""
    if m.get("acc") is None:
        return False
    body = c.split(">")[0].split("del")[0].split("ins")[0].split("dup")[0]
    if re.search(r"\d[+-]\d", body) and not m.get("exons_ok"):
        return False
    pos = []
    for tok in re.findall(r"[-*]?\d+", re.sub(r"(?<=\d)[+-]\d+", "", body[2:] if body.startswith("c.") else body)):
        if tok.startswith("-"):                      # 5' UTR: shared length next to the CDS
            if int(tok[1:]) > m.get("utr5", 0):
                return False
        elif tok.startswith("*"):                    # 3' UTR
            if int(tok[1:]) > m.get("utr3", 0):
                return False
        else:
            pos.append(int(tok))
    if pos and any(p in m.get("diff", ()) for p in range(min(pos), max(pos) + 1)):
        return False
    return bool(re.match(r"^c\.[-*]?\d", c))


def vep_lookup(hgvs_list, transcript=None, faf_min=None, verify_absence=True, log_sources=None):
    """hgvs_list: ['NM_000518.5:c.20A>T', ...] -> {hgvs: parsed dict}.

    faf_min: also look up the gnomAD filtering allele frequency (FAF95, grpmax) for variants whose grpmax AF is
    above this value (FAF can only lower a frequency, so below the BS1 threshold it cannot change BA1/BS1)."""
    res = {}
    for i in range(0, len(hgvs_list), 50):
        chunk = hgvs_list[i:i + 50]
        try:
            js = _vep_post(chunk)
        except OnlineError:
            if len(chunk) == 1:
                raise
            js = []
            for h in chunk:  # retry one by one so a single unparsable HGVS does not drop the batch
                try:
                    js.extend(_vep_post([h]) or [])
                except OnlineError:
                    pass
        for rec in js or []:
            res[rec.get("input", "")] = parse_vep_record(rec, _vep_alt(rec), transcript)
    try:
        _add_revel(res, transcript)
    except OnlineError:
        pass  # REVEL is optional; PP3/BP4 then fall back as before
    if verify_absence:
        # 1.0.4: a variant without a VEP-linked gnomAD frequency is checked again by sequence-equivalent matching
        # in gnomAD, then by coverage, before it counts as absent (PM2)
        from . import popcheck
        try:
            popcheck.verify(res, log_sources)
        except Exception as e:  # noqa: BLE001 - never let the check break the analysis
            for r in res.values():
                r.setdefault("population_check", {"status": "not_verified", "database": popcheck.DATABASE,
                                                  "result": f"absence check failed ({e})"})
    if faf_min is not None:
        _add_faf(res, faf_min)
    for r in res.values():
        r.pop("_loc", None)
        r.pop("_end", None)
    return res


def _gnomad_id(loc):
    """VEP location (chrom, start, input-strand alleles, strand) -> gnomAD variant id '12-102840479-G-A' for a
    single-nucleotide change, else None (indels need the preceding base, which VEP does not give)."""
    if not loc:
        return None
    chrom, start, al, strand = loc
    al = al.split("/")
    if len(al) != 2 or len(al[0]) != 1 or len(al[1]) != 1 or not set(al) <= set(_COMP):
        return None
    ref, alt = (al if strand != -1 else [_COMP[a] for a in al])
    return f"{chrom}-{start}-{ref}-{alt}"


FAF_QUERY = "v{i}: variant(variantId: \"{vid}\", dataset: gnomad_r4) {{ exome {{ filters faf95 {{ popmax popmax_population }} }} " \
            "genome {{ filters faf95 {{ popmax popmax_population }} }} }}"
FAF_QUERY_NOFILTERS = FAF_QUERY.replace("filters ", "")
_faf_filters = [True]   # 1.0.4: FAF95 from a dataset whose call failed gnomAD quality filters is not used


def fetch_faf(variant_ids):
    """{gnomAD variant id: {'faf95': x, 'group': 'nfe', 'dataset': 'exomes'} | None (not in gnomAD)}.

    FAF95 is the lower bound of the 95% confidence interval of the allele frequency in the group with the highest
    such bound (grpmax), as shown in the gnomAD browser and recommended by ClinGen SVI for BA1/BS1. The higher of
    the exome and genome values is used. Raises OnlineError if the API cannot be reached."""
    out = {}
    ids = list(dict.fromkeys(variant_ids))
    for i in range(0, len(ids), 20):
        chunk = ids[i:i + 20]
        tmpl = FAF_QUERY if _faf_filters[0] else FAF_QUERY_NOFILTERS
        q = "{ " + " ".join(tmpl.format(i=k, vid=v) for k, v in enumerate(chunk)) + " }"
        js = http(GNOMAD, data={"query": q}) or {}
        if _faf_filters[0] and not js.get("data") and any("filters" in str(e.get("message", ""))
                                                         for e in js.get("errors") or []):
            _faf_filters[0] = False
            q = "{ " + " ".join(FAF_QUERY_NOFILTERS.format(i=k, vid=v) for k, v in enumerate(chunk)) + " }"
            js = http(GNOMAD, data={"query": q}) or {}
        if not js.get("data") and js.get("errors"):
            msgs = "; ".join(str(e.get("message")) for e in js["errors"][:2])
            if not any("not found" in str(e.get("message", "")).lower() for e in js["errors"]):
                raise OnlineError(f"gnomAD API: {msgs}")
        data = js.get("data") or {}
        for k, vid in enumerate(chunk):
            d = data.get(f"v{k}")
            if not d:
                out[vid] = None
                continue
            best = None
            for ds in ("exome", "genome"):
                if (d.get(ds) or {}).get("filters"):
                    continue
                f = ((d.get(ds) or {}).get("faf95") or {})
                if f.get("popmax") is not None and (best is None or f["popmax"] > best["faf95"]):
                    best = {"faf95": float(f["popmax"]), "group": str(f.get("popmax_population") or ""),
                            "dataset": ds + "s"}
            failed_all = all((d.get(ds) or {}).get("filters") for ds in ("exome", "genome") if d.get(ds))
            if best is None and failed_all and any(d.get(ds) for ds in ("exome", "genome")):
                out[vid] = None     # only calls that failed quality filters: no reliable FAF95
            else:
                out[vid] = best or {"faf95": 0.0, "group": "", "dataset": ""}
    return out


def _add_faf(res, faf_min):
    todo = {}
    for h, r in res.items():
        g = r.get("grpmax_af") if r.get("grpmax_af") is not None else r.get("af")
        if g is None or g <= faf_min:
            continue
        vid = r.get("gnomad_id") or _gnomad_id(r.get("_loc"))
        if vid:
            todo.setdefault(vid, []).append(h)
        else:
            r["faf_note"] = "FAF95 not looked up (indel or position unknown)"
    if not todo:
        return
    try:
        faf = fetch_faf(list(todo))
    except OnlineError as e:
        for hs in todo.values():
            for h in hs:
                res[h]["faf_note"] = f"FAF95 lookup failed ({e})"
        return
    for vid, hs in todo.items():
        f = faf.get(vid)
        for h in hs:
            if f is None:
                res[h]["faf_note"] = "FAF95 not available (variant not found by the gnomAD API)"
            else:
                res[h].update({"faf95": f["faf95"], "faf95_group": f["group"], "faf95_dataset": f["dataset"],
                               "gnomad_id": vid})


# ------------------------------------------------------------------ MANE
LOOKUP = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/"


def parse_mane(js):
    """Ensembl lookup (expand=1, mane=1) -> {'select': 'NM_...', 'plus_clinical': ['NM_...'], 'ensembl': {...}}."""
    out = {"select": None, "plus_clinical": [], "ensembl": {}}

    def walk(o):
        if isinstance(o, dict):
            typ = str(o.get("type") or "").lower().replace(" ", "_")
            rs = o.get("refseq_match")
            if rs and "mane" in typ:
                if "plus" in typ:
                    if rs not in out["plus_clinical"]:
                        out["plus_clinical"].append(rs)
                else:
                    out["select"] = rs
                if o.get("id"):
                    out["ensembl"][rs] = f"{o['id']}.{o['version']}" if o.get("version") else o["id"]
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(js)
    return out


def fetch_mane(gene):
    return parse_mane(http(LOOKUP + urllib.parse.quote(gene) + "?" +
                           _q({"expand": 1, "mane": 1, "content-type": "application/json"})))


def mane_status(transcript, mane):
    """Label a RefSeq transcript against the gene's MANE transcripts:
    ('MANE Select' | 'MANE Plus Clinical' | 'not MANE' | 'unknown', text)."""
    if not transcript:
        return "unknown", "Transcript not known."
    if not mane or not (mane.get("select") or mane.get("plus_clinical")):
        return "unknown", "MANE status could not be determined (Ensembl lookup unavailable)."
    base = transcript.split(".")[0]
    sel = mane.get("select")
    if sel and sel.split(".")[0] == base:
        txt = f"{transcript} is the MANE Select transcript"
        if sel != transcript:
            txt += f" (current MANE version {sel})"
        return "MANE Select", txt + "."
    for pc in mane.get("plus_clinical") or []:
        if pc.split(".")[0] == base:
            return "MANE Plus Clinical", (f"{transcript} is a MANE Plus Clinical transcript"
                                          + (f" (MANE Select: {sel})" if sel else "") + ".")
    return "not MANE", (f"{transcript} is not a MANE transcript" + (f"; MANE Select is {sel}" if sel else "")
                        + ". Check that this transcript is appropriate for reporting (HGVS names and evidence may "
                        "differ from the MANE Select transcript).")


_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _add_revel(res, transcript=None):
    """REVEL for single-nucleotide changes that VEP returned without it.

    VEP attaches REVEL only to Ensembl transcripts, so an HGVS lookup on a RefSeq transcript
    (refseq=1) never carries a REVEL score. The same change is therefore looked up again by
    genomic position on the Ensembl transcripts, preferring the MANE Select transcript that
    corresponds to the RefSeq transcript."""
    todo = {}
    for h, r in res.items():
        loc = r.get("_loc")
        if "REVEL" in r or not loc:
            continue
        chrom, start, al, strand = loc
        al = al.split("/")
        if len(al) != 2 or len(al[0]) != 1 or len(al[1]) != 1 or not set(al) <= set(_COMP):
            continue
        ref, alt = (al if strand != -1 else [_COMP[a] for a in al])  # alleles are on the input strand
        todo.setdefault(f"{chrom} {start} . {ref} {alt} . . .", []).append(h)
    if not todo:
        return
    base = (transcript or "").split(".")[0]
    keys = list(todo)
    for i in range(0, len(keys), 50):
        chunk = keys[i:i + 50]
        js = http(VEP.replace("/hgvs", "/region") + "?" + _q({"REVEL": 1, "mane": 1,
                                                               "content-type": "application/json"}),
                  data={"variants": chunk}, timeout=60)
        for rec in js or []:
            k = rec.get("input", "")
            tcs = [t for t in rec.get("transcript_consequences", []) or [] if t.get("revel") is not None]
            if not tcs or k not in todo:
                continue
            mane = [t for t in tcs if str(t.get("mane_select", "")).split(".")[0] == base]
            score = float((mane or tcs)[0]["revel"]) if mane else max(float(t["revel"]) for t in tcs)
            for h in todo[k]:
                res[h]["REVEL"] = score


def _vep_alt(rec):
    """Alt allele of a single-base change from VEP's allele_string (input orientation, which is
    also how VEP keys the colocated gnomAD frequencies)."""
    al = str(rec.get("allele_string", "")).split("/")
    return al[1] if len(al) == 2 and len(al[1]) == 1 and al[1] in "ACGT" else None


# ------------------------------------------------------------------ build
def detect_gene_and_transcript(ref_record, ctx, resolve=True, log=None):
    """Gene symbol and transcript from: annotation/gene box, NM_ accession, '(GENE)', 'gene=GENE',
    'GN=GENE' (UniProt) in the header, or - online - an NP_ protein accession (via NCBI Protein)."""
    tx = ctx.get("transcript")
    gene = ctx.get("gene")
    text = f"{ref_record.id} {ref_record.description}"
    if not tx:
        m = re.search(r"(N[MR]_\d+\.\d+)", text)
        tx = m.group(1) if m else None
    npm = re.search(r"(NP_\d+\.\d+)", text)
    if npm and resolve and (not gene or not tx):
        try:
            pr = fetch_protein_record(npm.group(1))
            gene = gene or pr.get("gene")
            tx = tx or pr.get("transcript")
            if log:
                log(f"{npm.group(1)} -> gene {pr.get('gene')}, transcript {pr.get('transcript')} (NCBI Protein)")
        except Exception as e:
            if log:
                log(f"Could not resolve {npm.group(1)}: {e}")
    if not gene:
        m = (re.search(r"\(([A-Z0-9\-]{2,15})\)", text) or re.search(r"\bgene[=:]\s*([A-Za-z0-9\-]+)", text, re.I)
             or re.search(r"\bGN=([A-Za-z0-9\-]+)", text))
        if m:
            gene = m.group(1).upper()
        else:
            for tok in re.split(r"[\s_|,;]+", text):
                if re.fullmatch(r"[A-Z][A-Z0-9]{1,9}", tok) and not re.match(r"N[MRPG]$", tok):
                    from .knowledge import GENES
                    if tok in GENES:
                        gene = tok
                        break
    return gene, tx


def auto_annotation(gene, transcript=None, log=None, sources=("clinvar", "mane", "refseq", "uniprot", "gnomad")):
    """Build an annotation dict for a gene from public databases. Never raises."""
    log = log or (lambda *_: None)
    ann = {"gene": gene, "_online": {"retrieved": _dt.datetime.now().isoformat(timespec="seconds"),
                                     "sources": [], "errors": []}}
    meta = ann["_online"]
    known = []
    if "clinvar" in sources:
        try:
            known = fetch_clinvar(gene, log=log)
            ann["known_variants"] = known
            meta["sources"].append(f"ClinVar (E-utilities): {len(known)} P/LP variants")
            log(f"ClinVar: {len(known)} pathogenic/likely pathogenic variants")
        except Exception as e:
            meta["errors"].append(f"ClinVar: {e}")
    if "mane" in sources:
        try:
            mane = fetch_mane(gene)
            if mane.get("select") or mane.get("plus_clinical"):
                ann["mane"] = mane
                meta["sources"].append("Ensembl MANE: Select " + (mane.get("select") or "-")
                                       + (", Plus Clinical " + ", ".join(mane["plus_clinical"])
                                          if mane.get("plus_clinical") else ""))
        except Exception as e:
            meta["errors"].append(f"Ensembl MANE lookup: {e}")
    # transcript: given, else MANE Select, else the most common in ClinVar titles
    if not transcript and (ann.get("mane") or {}).get("select"):
        transcript = ann["mane"]["select"]
        log(f"Transcript: {transcript} (MANE Select)")
    if not transcript and known:
        transcript = Counter(k["transcript"] for k in known if k.get("transcript")).most_common(1)[0][0]
    if transcript:
        ann["transcript"] = transcript
        known_tx = [k for k in known if not k.get("transcript") or k["transcript"].split(".")[0] == transcript.split(".")[0]]
        if known:
            ann["known_variants"] = known_tx
            # gene-level facts (is loss of function a disease mechanism?) do not depend on which transcript the
            # variants were described on; residue-level ones (hotspots, PS1/PM5) do
            ann["_gene_truncating_all"] = sum(1 for k in known if _is_truncating(k))
    if "refseq" in sources and transcript:
        try:
            gb = fetch_refseq(transcript)
            ann["_refseq"] = gb
            ann["protein_id"] = gb.get("protein_id")
            if gb.get("exon_boundaries_c") is not None:
                ann["exon_boundaries_c"] = gb["exon_boundaries_c"]
            meta["sources"].append(f"NCBI RefSeq {transcript}: CDS {gb.get('cds')}, {gb.get('n_exons', '?')} exons")
        except Exception as e:
            meta["errors"].append(f"RefSeq: {e}")
    if "uniprot" in sources:
        try:
            up = fetch_uniprot(gene)
            if up:
                ann["domains"] = up["domains"]
                if up["diseases"]:
                    ann["diseases"] = up["diseases"]
                    inh = {m for d in up["diseases"] for m in d["inheritance"].split("/") if m}
                    if len(inh) == 1:
                        ann["inheritance"] = inh.pop()
                    elif inh:
                        ann["inheritance"] = "/".join(sorted(inh))
                ann["function"] = up.get("function", "")
                ann["_critical_sites"] = up["critical_sites"]
                meta["sources"].append(f"UniProt {up.get('uniprot')}: {len(up['domains'])} domains/regions, "
                                       f"{len(up['diseases'])} disease(s)")
        except Exception as e:
            meta["errors"].append(f"UniProt: {e}")
    if "gnomad" in sources:
        try:
            gc = fetch_gnomad_constraint(gene)
            ann["constraint"] = gc
            if gc.get("mis_z") is not None and gc["mis_z"] >= 3.09:
                ann["missense_constrained"] = True
            meta["sources"].append(f"gnomAD constraint: LOEUF {gc.get('loeuf')}, missense Z {gc.get('mis_z')}")
        except Exception as e:
            meta["errors"].append(f"gnomAD: {e}")
    derive_gene_evidence(ann)
    return ann


def _is_truncating(k):
    return bool(re.search(r"(Ter|\*|fs)", k.get("hgvs_p", "")) or re.search(r"c\.\d+[+-][12][ACGT]>", k.get("hgvs_c", "")))


def derive_gene_evidence(ann, leave_one_out=False):
    """Derive LOF mechanism and hotspots from the known P/LP variants and constraint.

    The LOF count uses the gene's ClinVar P/LP variants on any transcript (``_gene_truncating_all``); with
    ``leave_one_out`` that count is reduced by one, since the tested variant may be among them under another
    transcript's c. description."""
    known = ann.get("known_variants") or []
    n_trunc = sum(1 for k in known if _is_truncating(k))
    if ann.get("_gene_truncating_all") is not None:
        n_trunc = max(n_trunc, ann["_gene_truncating_all"] - (1 if leave_one_out else 0))
    loeuf = (ann.get("constraint") or {}).get("loeuf")
    notes = ann.setdefault("_derived", [])
    if "lof_mechanism" not in ann:
        if n_trunc >= 3:
            ann["lof_mechanism"] = True
            ann["_lof_derived"] = "clinvar"     # remembered so leave-one-out can recount without the target
            notes.append(f"LOF mechanism inferred: {n_trunc} P/LP truncating/canonical-splice variants in ClinVar.")
        elif loeuf is not None and loeuf < 0.35:
            ann["lof_mechanism"] = True
            notes.append(f"LOF mechanism inferred from gnomAD LOEUF {loeuf:.2f} (<0.35).")
    # hotspots: residues with >= 2 different P/LP missense changes
    pos = Counter()
    for k in known:
        m = re.match(r"^p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$", k.get("hgvs_p", ""))
        if m and m.group(3) not in ("Ter",) and AA1.get(m.group(1)):
            pos[int(m.group(2))] += 1
    hs = sorted(p for p, n in pos.items() if n >= 2)
    if hs:
        ann["_hotspots_derived"] = sorted(set(hs) - set(ann.get("hotspots", [])))
        ann["hotspots"] = sorted(set(ann.get("hotspots", [])) | set(hs))
        notes.append(f"{len(hs)} missense hotspot residue(s) (>=2 distinct P/LP missense in ClinVar).")
    return ann


def recalc_gene_evidence(ctx, fixed_hotspots=(), fixed_lof=None):
    """Leave-one-out (benchmarking): recount the ClinVar-derived gene-level evidence after the tested
    variant has been removed from ctx['known_variants'].

    Hotspots ('>=2 distinct P/LP missense at a residue') and the loss-of-function mechanism ('>=3 P/LP
    truncating variants') are derived from ClinVar before the exclusion, so the tested variant could
    count towards its own PM1/PVS1 evidence. Values from the built-in gene list or the user's annotation
    (``fixed_hotspots``, ``fixed_lof``) are kept as they are.
    """
    before_hs = set(ctx.get("hotspots") or [])
    before_lof = ctx.get("lof_mechanism")
    prior_derived = set(ctx.get("_hotspots_derived") or [])
    tmp = {"known_variants": ctx.get("known_variants") or [], "constraint": ctx.get("constraint") or {},
           "_gene_truncating_all": ctx.get("_gene_truncating_all")}
    if fixed_lof is not None:
        tmp["lof_mechanism"] = fixed_lof
    derive_gene_evidence(tmp, leave_one_out=True)
    keep = (before_hs - prior_derived) | set(fixed_hotspots or [])
    # removing a variant can only take hotspots away, never add ones that were not in effect before
    ctx["hotspots"] = sorted(keep | (set(tmp.get("_hotspots_derived") or []) & before_hs))
    ctx["_hotspots_derived"] = tmp.get("_hotspots_derived") or []
    if ctx.get("_lof_derived") == "clinvar" and fixed_lof is None:
        ctx["lof_mechanism"] = tmp.get("lof_mechanism")
        ctx["_lof_derived"] = tmp.get("_lof_derived")
    notes = []
    lost = sorted(before_hs - set(ctx["hotspots"]))
    if lost:
        notes.append(f"Leave-one-out: hotspot residue(s) {', '.join(map(str, lost))} no longer qualify without the "
                     "tested variant.")
    if bool(before_lof) and not ctx.get("lof_mechanism"):
        notes.append("Leave-one-out: the loss-of-function mechanism is no longer supported without the tested variant.")
    ctx.setdefault("_derived", [])
    ctx["_derived"] = list(ctx["_derived"]) + notes
    return notes


def merge_annotation(base, auto, manual_known=None):
    """auto < built-in knowledge < user annotation file; manual known variants appended."""
    out = dict(auto or {})
    for k, v in (base or {}).items():
        if k == "known_variants":
            continue
        if k == "references":
            out[k] = v
            continue
        out[k] = v
    kv = list((auto or {}).get("known_variants", [])) + list((base or {}).get("known_variants", []))
    kv += list(manual_known or [])
    seen, merged = set(), []
    for x in reversed(kv):  # later (manual/user) entries take precedence
        key = (x.get("hgvs_c") or "") + "|" + (x.get("hgvs_p") or "")
        if key not in seen:
            seen.add(key)
            merged.append(x)
    out["known_variants"] = list(reversed(merged))
    return out


def parse_known_variants_text(text, default_source="User list"):
    """Parse manual known-variant entries.

    One per line; separators: tab, comma, semicolon or '|'. Columns may be any of
    c. notation, p. notation, classification, source (order free; detected by pattern).
    Lines starting with '#' and header lines are ignored. Also accepts JSON lists.
    """
    text = (text or "").strip()
    if not text:
        return []
    if text.startswith("["):
        return [dict(x, source=x.get("source", default_source)) for x in json.loads(text)]
    out = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.lower().startswith(("hgvs", "variant", "c.\t")):
            continue
        parts = [p.strip() for p in re.split(r"[\t,;|]", line) if p.strip()]
        rec = {"hgvs_c": "", "hgvs_p": "", "classification": "Pathogenic", "source": default_source}
        rest = []
        for p in parts:
            pp = p.split(":", 1)[1] if re.match(r"^N[MP]_\d", p) and ":" in p else p
            if pp.startswith("c."):
                rec["hgvs_c"] = pp
            elif pp.startswith("p."):
                rec["hgvs_p"] = pp
            elif re.match(r"^(likely\s+)?pathogenic|^(likely\s+)?benign|^uncertain|^vus$|^p$|^lp$", pp, re.I):
                rec["classification"] = {"p": "Pathogenic", "lp": "Likely pathogenic", "vus": "Uncertain significance"}.get(
                    pp.lower(), pp[0].upper() + pp[1:])
            elif re.match(r"^[A-Z]\d+[A-Z*]$", pp):
                rec["hgvs_p"] = _one_letter_to_hgvs(pp)
            else:
                rest.append(p)
        if rest:
            rec["source"] = " ".join(rest)
        if rec["hgvs_c"] or rec["hgvs_p"]:
            out.append(rec)
    return out


def check_connection():
    """Quick reachability test of each service (no cache). Returns list of (service, ok, message)."""
    tests = [
        ("NCBI (ClinVar / RefSeq)", EUTILS + "einfo.fcgi?db=clinvar&retmode=json", None),
        ("UniProt", UNIPROT + "?query=gene_exact:SOD1+AND+organism_id:9606&format=json&size=1&fields=accession", None),
        ("gnomAD", GNOMAD, {"query": "{__typename}"}),
        ("Ensembl VEP", "https://rest.ensembl.org/info/ping?content-type=application/json", None),
    ]
    out = []
    for name, url, data in tests:
        host = urllib.parse.urlparse(url).netloc
        _dead_hosts.pop(host, None)
        try:
            http(url, data=data, use_cache=False, timeout=15)
            out.append((name, True, "OK"))
        except Exception as e:
            out.append((name, False, str(e).split(": ", 1)[-1]))
    # the data CLAVAGEN reads, not only the servers: HBB c.20A>T (rs334, chr11:5227002 T>A on GRCh38)
    try:
        r = vep_lookup(["NM_000518.5:c.20A>T"], "NM_000518.5").get("NM_000518.5:c.20A>T") or {}
        ok = r.get("grpmax_af") is not None
        out.append(("gnomAD per-population AF (VEP)", ok,
                    f"HBB c.20A>T grpmax AF {r['grpmax_af']:.4g} ({r['grpmax_group']}, {r['grpmax_dataset']})" if ok
                    else "per-population frequencies not returned"))
    except Exception as e:
        out.append(("gnomAD per-population AF (VEP)", False, str(e).split(": ", 1)[-1]))
    try:
        f = fetch_faf(["11-5227002-T-A"]).get("11-5227002-T-A")
        out.append(("gnomAD FAF95 (grpmax)", bool(f and f["faf95"] > 0),
                    f"HBB c.20A>T FAF95 {f['faf95']:.4g} ({f['group']}, {f['dataset']})" if f else "variant not found"))
    except Exception as e:
        out.append(("gnomAD FAF95 (grpmax)", False, str(e).split(": ", 1)[-1]))
    # 1.0.4: the absence check behind PM2 (reference sequence, gnomAD region variants, gnomAD coverage)
    from . import popcheck
    try:
        w = popcheck.fetch_windows({"x": ("11", 5227002, 5227002)}).get("x")
        vs = popcheck.fetch_region_variants({"x": ("11", 5226992, 5227012)}).get("x") or []
        hit = any(v.get("variant_id") == "11-5227002-T-A" for v in vs)
        out.append(("gnomAD indel matching", bool(w) and hit,
                    f"reference window {'OK' if w else 'missing'}; {len(vs)} gnomAD variants in the HBB test region"
                    + ("" if hit else " (c.20A>T not found)")
                    + ("; quality filters read" if popcheck._filters_supported[0]
                       else "; quality filters NOT available from the API")))
    except Exception as e:
        out.append(("gnomAD indel matching", False, str(e).split(": ", 1)[-1]))
    try:
        cov = popcheck.fetch_coverage({"x": ("11", 5227002, 5227002)}).get("x")
        out.append(("gnomAD coverage", bool(cov),
                    ", ".join(f"{k} {100 * v:.0f}% >=20x" for k, v in cov.items() if v is not None) if cov
                    else "coverage not returned: PM2 absences will be marked 'coverage not assessed'"))
    except Exception as e:
        out.append(("gnomAD coverage", False, str(e).split(": ", 1)[-1]))
    try:
        m = fetch_mane("HBB")
        out.append(("Ensembl MANE", bool(m.get("select")), f"HBB MANE Select {m.get('select') or 'not returned'}"))
    except Exception as e:
        out.append(("Ensembl MANE", False, str(e).split(": ", 1)[-1]))
    try:
        import certifi  # noqa: F401
        out.append(("Certificates", True, "certifi installed"))
    except ImportError:
        out.append(("Certificates", True, "using system certificate store"))
    return out

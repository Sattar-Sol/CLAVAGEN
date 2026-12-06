"""CLAVAGEN 1.0.4: gnomAD absence check (indel matching, coverage), PM2 states, status labels, conflicting-evidence
label, generic-threshold warning and the change-impact report."""
import csv

from clavagen import online, popcheck
from clavagen.acmg import combine, evaluate, Criterion, POINTS_NOTE
from clavagen.compare import compare

#               position: 1001 ...
WIN = "ACGTACGTAC" + "ATTTTCGG" + "GGCCAATTGGCCAATT" * 10   # window starting at 1001; A at 1011, TTTT at 1012-1015


# ------------------------------------------------------------------ sequence-equivalent matching
def test_deletion_in_a_run_matches_any_position():
    ws = 1001
    # deleting one T from the TTTT run, written at the last T (3' rule, HGVS) and as gnomAD writes it (anchored, left)
    hap_3prime = popcheck.haplotype(WIN, ws, 1015, "T", "")
    hap_gnomad = popcheck.haplotype(WIN, ws, 1011, "AT", "A")
    assert hap_3prime == hap_gnomad
    assert popcheck.left_normalised(WIN, ws, 1015, "T", "") == (1011, "AT", "A")


def test_insertion_and_mismatch():
    ws = 1001
    # insert T after the run (VEP: start=end+1) == gnomAD anchored left insertion
    assert popcheck.haplotype(WIN, ws, 1016, "", "T") == popcheck.haplotype(WIN, ws, 1011, "A", "AT")
    assert popcheck.left_normalised(WIN, ws, 1016, "", "T") == (1011, "A", "AT")
    assert popcheck.haplotype(WIN, ws, 1012, "G", "") is None           # reference base does not match


def test_minus_strand_alleles():
    assert popcheck.plus_strand_alleles("AG/-", -1) == ("CT", "")
    assert popcheck.plus_strand_alleles("-/A", 1) == ("", "A")


# ------------------------------------------------------------------ verify(): found / absent / coverage
def _fake_http(region_variants, coverage):
    def fake(url, data=None, **kw):
        if url.startswith(popcheck.SEQ_URL):
            out = []
            for q in data["regions"]:
                a, b = q.split(":")[1].split("..")
                out.append({"query": q, "seq": WIN[int(a) - 1001:int(b) - 1001 + 1]})
            return out
        q = data["query"]
        if "variants(dataset" in q:
            return {"data": {"r0": {"variants": region_variants}}}
        if coverage == "error":
            return {"errors": [{"message": "Cannot query field coverage"}]}
        return {"data": {"c0": {"coverage": coverage}}}
    return fake


def _res():
    # VEP: deletion of one T, given at 1015..1015, no gnomAD frequency linked
    return {"NM_1.1:c.10del": {"_loc": ("7", 1015, "T/-", 1), "_end": 1015}}


def _patch(monkeypatch, fake):
    monkeypatch.setattr(online, "http", fake)
    monkeypatch.setattr(popcheck, "WINDOW", 10)


def test_indel_found_after_matching(monkeypatch):
    gv = {"variant_id": "7-1011-AT-A", "pos": 1011, "ref": "AT", "alt": "A",
          "exome": {"ac": 30, "an": 1000, "populations": [{"id": "nfe", "ac": 20, "an": 400},
                                                         {"id": "fin", "ac": 9, "an": 10}]},
          "genome": {"ac": 1, "an": 100, "populations": []}}
    _patch(monkeypatch, _fake_http([gv], None))
    res = _res()
    popcheck.verify(res)
    r = res["NM_1.1:c.10del"]
    assert r["population_check"]["status"] == "found_after_matching"
    assert abs(r["af"] - 0.03) < 1e-9 and r["gnomad_id"] == "7-1011-AT-A"
    assert r["grpmax_group"] == "nfe"                     # fin is excluded from grpmax


def test_absent_with_and_without_coverage(monkeypatch):
    cov_hi = {"exome": [{"pos": 1015, "over_20": 0.95}], "genome": [{"pos": 1015, "over_20": 0.4}]}
    cov_lo = {"exome": [{"pos": 1015, "over_20": 0.1}], "genome": [{"pos": 1015, "over_20": 0.2}]}
    for cov, want in ((cov_hi, "absent_covered"), (cov_lo, "absent_low_coverage"), ("error", "absent_coverage_unknown")):
        _patch(monkeypatch, _fake_http([{"variant_id": "7-1020-G-C", "pos": 1020, "ref": "G", "alt": "C"}], cov))
        res = _res()
        popcheck.verify(res)
        assert res["NM_1.1:c.10del"]["population_check"]["status"] == want
        assert "7-1011-AT-A" in res["NM_1.1:c.10del"]["population_check"]["normalised"]


def test_found_by_vep_is_recorded():
    res = {"h": {"af": 0.01}}
    popcheck.verify(res)
    assert res["h"]["population_check"]["status"] == "found"


# ------------------------------------------------------------------ PM2 decision
def _v():
    return {"hgvs_c": "c.1222C>T", "hgvs_p": "p.Arg408Trp", "consequence": "missense_variant", "kind": "SNV",
            "mol_type": "dna", "domains": [], "aa_pos": 408, "notes": []}


def _pm2(status):
    ctx = {"gene": "PAH", "transcript": "NM_000277.3", "inheritance": "AR", "known_variants": [], "hotspots": [],
           "population": {}, "insilico": {}, "population_dataset": "gnomAD v4"}
    if status:
        ctx["population_check"] = {"c.1222C>T": {"status": status, "database": "gnomAD", "query": "q",
                                                 "coverage": "exome 95% of samples >=20x"}}
    return next(c for c in evaluate(_v(), ctx) if c.code == "PM2")


def test_pm2_states():
    assert _pm2("absent_covered").status == "met"
    lo = _pm2("absent_low_coverage")
    assert lo.status == "needs_review" and lo.points == 0 and "not applied automatically" in lo.rationale
    unk = _pm2("absent_coverage_unknown")
    assert unk.status == "met" and "may be affected by variant representation" in unk.rationale
    assert "Generic frequency threshold used" in _pm2(None).rationale


def test_status_labels():
    assert Criterion("PM2", "needs_review").to_dict()["status_label"] == "Needs review"
    assert Criterion("PM2", "met", "Supporting").to_dict()["status_label"] == "Applied"
    assert Criterion("PM2", "not_met").to_dict()["status_label"] == "Not applied"
    assert Criterion("PM2", "not_evaluated").to_dict()["status_label"] == "Not evaluated"


def test_conflict_label_and_points_note():
    crit = [Criterion("PVS1", "met", "VeryStrong"), Criterion("PM2", "met", "Supporting"),
            Criterion("BS1", "met", "Strong"), Criterion("BP4", "met", "Supporting")]
    r = combine(crit)
    assert r["classification"] == "Uncertain significance"
    assert r["conflict_label"].startswith("Conflicting evidence: Likely pathogenic and Likely benign criteria both met")
    assert "Final classification: VUS" in r["conflict_label"] and POINTS_NOTE in r["conflict_label"]
    assert r["points_note"] == ""                          # points class (VUS, 4 points) agrees with the final class
    r4 = combine([Criterion("PS1", "met", "Strong"), Criterion("PS3", "met", "Strong")])   # 2 PS = P; 8 points = LP
    assert r4["classification"] == "Pathogenic" and r4["points_classification"] == "Likely pathogenic"
    assert r4["points_note"] == POINTS_NOTE                # the two results differ: the note explains which is final
    # one opposing criterion does not override: PVS1 + PM2 + one BP stays LP
    r2 = combine([Criterion("PVS1", "met", "VeryStrong"), Criterion("PM2", "met", "Supporting"),
                  Criterion("BP4", "met", "Supporting")])
    assert r2["classification"] == "Likely pathogenic" and not r2["conflict_label"]
    # BA1 stays stand-alone Benign, not a conflict
    r3 = combine([Criterion("BA1", "met", "StandAlone"), Criterion("PM1", "met", "Moderate"),
                  Criterion("PM5", "met", "Moderate"), Criterion("PP3", "met", "Supporting")])
    assert r3["classification"] == "Benign" and not r3["conflict_label"]


# ------------------------------------------------------------------ change-impact report
def _write(path, rows):
    cols = list(rows[0])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def test_compare_runs(tmp_path):
    base = {"gene": "SOS1", "transcript": "NM_1.1", "variant_type": "UTR", "status": "ok", "expert_class": "Benign"}
    old = [dict(base, hgvs_c="c.*10del", tool_class="Uncertain significance", tool_criteria="PM2_Supporting"),
           dict(base, hgvs_c="c.5A>G", tool_class="Benign", tool_criteria="BA1")]
    new = [dict(base, hgvs_c="c.*10del", tool_class="Benign", tool_criteria="BA1", pm2_status="not_met",
                population_check="found_after_matching"),
           dict(base, hgvs_c="c.5A>G", tool_class="Benign", tool_criteria="BA1", pm2_status="not_met",
                population_check="found")]
    _write(tmp_path / "old.tsv", old)
    _write(tmp_path / "new.tsv", new)
    r = compare(str(tmp_path / "old.tsv"), str(tmp_path / "new.tsv"), str(tmp_path / "out"))
    assert r["both"] == 2 and r["changed"] == 1
    md = (tmp_path / "out" / "change_impact.md").read_text()
    assert "now agrees (3-tier): 1" in md and "found_after_matching" in md


def test_failed_quality_filters_are_not_used():
    from clavagen import popcheck
    var = {"variant_id": "1-100-A-AT", "pos": 100, "ref": "A", "alt": "AT",
           "exome": {"ac": 500, "an": 100000, "filters": ["AS_VQSR"], "populations": []},
           "genome": {"ac": 1, "an": 50000, "filters": [], "populations": []}}
    afs, _ = popcheck.frequencies(var, set())
    assert "gnomade" not in afs and abs(afs["gnomadg"] - 2e-5) < 1e-12
    var["genome"]["filters"] = ["AC0"]
    assert popcheck.frequencies(var, set()) == ({}, {})
    assert popcheck.failed_filters(var) == {"exome": ["AS_VQSR"], "genome": ["AC0"]}


def test_pm2_needs_review_when_only_failed_calls(monkeypatch):
    from clavagen import popcheck
    w = "GGGGGCAAAAAAAAGGGGG"
    monkeypatch.setattr(popcheck, "fetch_windows", lambda locs: {k: (1, w) for k in locs})
    monkeypatch.setattr(popcheck, "fetch_region_variants", lambda regs: {k: [
        {"variant_id": "1-6-C-CA", "pos": 6, "ref": "C", "alt": "CA",
         "exome": {"ac": 400, "an": 100000, "filters": ["AS_VQSR"], "populations": []}, "genome": None}]
        for k in regs})
    monkeypatch.setattr(popcheck, "fetch_coverage", lambda regs: {})
    # patient: A inserted at the end of the A run (VEP style insertion: start = end + 1)
    res = {"x": {"_loc": ("1", 15, "-/A", 1), "_end": 14}}
    popcheck.verify(res)
    pc = res["x"]["population_check"]
    assert pc["status"] == "found_failed_qc" and "af" not in res["x"]
    qc = _pm2("found_failed_qc")
    assert qc.status == "needs_review" and "failed gnomAD quality filters" in qc.rationale


def test_refused_batch_is_retried_region_by_region(monkeypatch):
    from clavagen import popcheck
    calls = []

    def gql(q):
        n = q.count("region(")
        calls.append(n)
        if n > 1:
            raise RuntimeError("gnomad.broadinstitute.org: server answered HTTP 400 (Bad Request)")
        if '"2"' in q:
            raise RuntimeError("HTTP 400 (Bad Request)")
        return {"r0": {"variants": [{"variant_id": "x"}]}}, []
    monkeypatch.setattr(popcheck, "_gql", gql)
    out = popcheck.fetch_region_variants({"a": ("1", 1, 10), "b": ("2", 1, 10), "c": ("3", 1, 10)})
    assert set(out) == {"a", "c"} and "b" in popcheck._errors and calls[0] == 3
    assert popcheck._filters_supported[0]


def test_ac0_counts_as_absent(monkeypatch):
    from clavagen import popcheck
    w = "GGGGGCAAAAAAAAGGGGG"
    monkeypatch.setattr(popcheck, "fetch_windows", lambda locs: {k: (1, w) for k in locs})
    monkeypatch.setattr(popcheck, "fetch_region_variants", lambda regs: {k: [
        {"variant_id": "1-6-C-CA", "pos": 6, "ref": "C", "alt": "CA",
         "exome": {"ac": 0, "an": 100000, "filters": ["AC0"], "populations": []}, "genome": None}] for k in regs})
    monkeypatch.setattr(popcheck, "fetch_coverage", lambda regs: {k: {"exome": 0.9, "genome": 0.9} for k in regs})
    res = {"x": {"_loc": ("1", 15, "-/A", 1), "_end": 14}}
    popcheck.verify(res)
    pc = res["x"]["population_check"]
    assert pc["status"] == "absent_covered" and "no high-quality allele" in pc["result"] and "af" not in res["x"]

"""CLAVAGEN 1.0.3: gnomAD grpmax/FAF95, MANE labelling, expert-check flags, classification history, re-analysis."""
import csv
import json
import os
import re
import shutil
import subprocess

import pytest

from clavagen import online
from clavagen.acmg import combine, evaluate
from clavagen.cohort import reanalyse_run, run_cohort
from clavagen.examples import HBB_CDS, write_examples


# ------------------------------------------------------------------ population (grpmax / FAF95)
def _vep_rec(freqs, alleles="G/A", strand=1):
    return {"input": "NM_000277.3:c.1A>G", "seq_region_name": "12", "start": 102917130, "allele_string": alleles,
            "strand": strand, "colocated_variants": [{"id": "rs1", "frequencies": {"A": freqs}}],
            "transcript_consequences": []}


def test_grpmax_excludes_bottlenecked_groups():
    r = online.parse_vep_record(_vep_rec({"gnomade": 0.002, "gnomade_fin": 0.04, "gnomade_asj": 0.03,
                                          "gnomade_nfe": 0.003, "gnomadg_afr": 0.006, "gnomadg_mid": 0.05}), alt="A")
    assert r["af"] == 0.002
    assert (r["grpmax_af"], r["grpmax_group"], r["grpmax_dataset"]) == (0.006, "afr", "genomes")
    assert r["af_pops"]["gnomade_fin"] == 0.04          # kept for display, not used for grpmax


def test_gnomad_id_and_strand():
    assert online._gnomad_id(("12", 100, "G/A", 1)) == "12-100-G-A"
    assert online._gnomad_id(("12", 100, "G/A", -1)) == "12-100-C-T"    # HGVS alleles are on the transcript strand
    assert online._gnomad_id(("12", 100, "GA/-", 1)) is None             # indel: no anchor base from VEP


def test_fetch_faf_parses_aliases(monkeypatch):
    seen = {}

    def fake(url, data=None, **kw):
        seen["q"] = data["query"]
        return {"data": {"v0": {"exome": {"faf95": {"popmax": 0.012, "popmax_population": "nfe"}},
                                "genome": {"faf95": {"popmax": 0.02, "popmax_population": "afr"}}},
                         "v1": None},
                "errors": [{"message": "Variant not found"}]}
    monkeypatch.setattr(online, "http", fake)
    out = online.fetch_faf(["1-10-A-G", "1-11-C-T"])
    assert 'variantId: "1-10-A-G", dataset: gnomad_r4' in seen["q"] and "faf95 { popmax popmax_population }" in seen["q"]
    assert out["1-10-A-G"] == {"faf95": 0.02, "group": "afr", "dataset": "genomes"}
    assert out["1-11-C-T"] is None


def test_faf_only_above_threshold_and_failure_is_noted(monkeypatch):
    res = {"a": {"af": 0.01, "grpmax_af": 0.02, "_loc": ("1", 10, "A/G", 1)},
           "b": {"af": 0.00001, "grpmax_af": 0.00002, "_loc": ("1", 11, "C/T", 1)},
           "c": {"af": 0.03, "grpmax_af": 0.03, "_loc": ("1", 12, "CA/-", 1)}}
    calls = []
    monkeypatch.setattr(online, "fetch_faf", lambda ids: calls.append(ids) or {"1-10-A-G": {"faf95": 0.015,
                                                                                            "group": "nfe",
                                                                                            "dataset": "exomes"}})
    online._add_faf(res, 0.005)
    assert calls == [["1-10-A-G"]]                                   # only above BS1, only SNVs
    assert res["a"]["faf95"] == 0.015 and "faf95" not in res["b"] and "indel" in res["c"]["faf_note"]

    def boom(ids):
        raise online.OnlineError("gnomad.broadinstitute.org: rate limited")
    monkeypatch.setattr(online, "fetch_faf", boom)
    res2 = {"a": {"af": 0.01, "grpmax_af": 0.02, "_loc": ("1", 10, "A/G", 1)}}
    online._add_faf(res2, 0.005)
    assert "lookup failed" in res2["a"]["faf_note"]


def _ctx(pop, **kw):
    ctx = {"gene": "PAH", "transcript": "NM_000277.3", "inheritance": "AR", "known_variants": [], "hotspots": [],
           "population": {"c.1222C>T": pop}, "insilico": {}, "population_dataset": "gnomAD v4"}
    ctx.update(kw)
    return ctx


def _v():
    return {"hgvs_c": "c.1222C>T", "hgvs_p": "p.Arg408Trp", "consequence": "missense_variant", "kind": "SNV",
            "mol_type": "dna", "domains": [], "aa_pos": 408, "notes": []}


def _codes(pop):
    return {c.code: c for c in evaluate(_v(), _ctx(pop)) if c.status == "met"}


def test_bs1_uses_faf95_and_pm2_stays_on_overall_af():
    # overall AF low, grpmax above BS1 (AR default 0.01): BS1 from grpmax when FAF95 is missing
    m = _codes({"af": 0.002, "grpmax_af": 0.02, "grpmax_group": "afr", "grpmax_dataset": "exomes"})
    assert "BS1" in m and "grpmax AF 0.02 (afr" in m["BS1"].rationale and "overall AF 0.002" in m["BS1"].rationale
    # FAF95 below BS1 although the grpmax AF is above it: no BS1 (FAF is the ClinGen measure), no PM2
    m = _codes({"af": 0.002, "grpmax_af": 0.02, "faf95": 0.008, "faf95_group": "afr", "faf95_dataset": "exomes"})
    assert "BS1" not in m and "PM2" not in m
    # FAF95 above BA1
    m = _codes({"af": 0.04, "grpmax_af": 0.07, "faf95": 0.06, "faf95_group": "nfe", "faf95_dataset": "genomes"})
    assert "BA1" in m and "FAF95 0.06" in m["BA1"].rationale
    # PM2 on the overall AF (AR threshold 0.0005); a higher grpmax AF is noted and flagged, not used
    m = _codes({"af": 0.0001, "grpmax_af": 0.004, "grpmax_group": "sas", "grpmax_dataset": "genomes"})
    assert "PM2" in m and "more frequent in one group (grpmax AF 0.004 (sas" in m["PM2"].rationale
    from clavagen.review import variant_flags
    v = dict(_v(), classification="Uncertain significance", grpmax_af=0.004, grpmax_group="sas",
             zygosity="heterozygous", criteria=[c.to_dict() for c in evaluate(_v(), _ctx(
                 {"af": 0.0001, "grpmax_af": 0.004, "grpmax_group": "sas", "grpmax_dataset": "genomes"}))])
    assert any("more frequent in one group (grpmax AF 0.004, sas)" in f for f in variant_flags(v, _ctx({})))
    m = _codes({"af": 0.00001, "grpmax_af": 0.00003})
    assert "PM2" in m and "Note" not in m["PM2"].rationale
    m = _codes({"af": 0.001})
    assert "PM2" not in m


# ------------------------------------------------------------------ MANE
def test_parse_mane_and_status():
    js = {"Transcript": [
        {"id": "ENST00000553106", "MANE": [{"type": "MANE_Select", "refseq_match": "NM_000277.3",
                                            "id": "ENST00000553106", "version": 6}]},
        {"id": "ENST1", "MANE": [{"type": "MANE_Plus_Clinical", "refseq_match": "NM_001354304.2"}]}]}
    m = online.parse_mane(js)
    assert m["select"] == "NM_000277.3" and m["plus_clinical"] == ["NM_001354304.2"]
    assert m["ensembl"]["NM_000277.3"] == "ENST00000553106.6"
    assert online.mane_status("NM_000277.3", m)[0] == "MANE Select"
    st, txt = online.mane_status("NM_000277.2", m)
    assert st == "MANE Select" and "current MANE version NM_000277.3" in txt
    assert online.mane_status("NM_001354304.2", m)[0] == "MANE Plus Clinical"
    st, txt = online.mane_status("NM_999.1", m)
    assert st == "not MANE" and "MANE Select is NM_000277.3" in txt
    assert online.mane_status("NM_000277.3", None)[0] == "unknown"


def test_auto_annotation_prefers_mane_select(monkeypatch):
    monkeypatch.setattr(online, "fetch_clinvar", lambda g, log=None: [
        {"transcript": "NM_000001.1", "hgvs_c": "c.1A>G", "classification": "Pathogenic"},
        {"transcript": "NM_000001.1", "hgvs_c": "c.2T>G", "classification": "Pathogenic"}])
    monkeypatch.setattr(online, "fetch_mane", lambda g: {"select": "NM_000002.3", "plus_clinical": [], "ensembl": {}})
    ann = online.auto_annotation("GENE", None, sources=("clinvar", "mane"))
    assert ann["transcript"] == "NM_000002.3"
    assert any("Ensembl MANE: Select NM_000002.3" in s for s in ann["_online"]["sources"])


# ------------------------------------------------------------------ expert-check flags
def test_review_flags():
    from clavagen.review import variant_flags
    ctx = _ctx({"af": 0.00001, "grpmax_af": 0.00002}, _online={"sources": []}, mane_status="not MANE",
               mane_note="NM_1.1 is not a MANE transcript; MANE Select is NM_000277.3.")
    v = dict(_v(), classification="Pathogenic", acmg_classification="Uncertain significance",
             classification_basis="ClinVar 1★ (criteria provided, single submitter; limited review)",
             clinvar_stars=1, zygosity="homozygous/hemizygous (apparent)",
             criteria=[{"code": "PP3", "label": "PP3", "status": "met", "source": "heuristic"},
                       {"code": "PS3", "label": "PS3", "status": "met", "source": "clinical"}],
             reclassification={"class_changed": True, "previous_class": "Uncertain significance",
                               "previous_date": "2026-01-02T10:00:00", "added": ["PS3"], "removed": []})
    f = " || ".join(variant_flags(v, ctx, {"sex": "female"}))
    for needle in ("not a MANE transcript", "uncalibrated heuristic", "automated ACMG criteria give Uncertain",
                   "fewer than 2 stars", "Clinical evidence entered by the user (PS3)", "Apparently homozygous",
                   "Reclassified since the analysis of 2026-01-02: Uncertain significance -> Pathogenic"):
        assert needle in f, needle
    clean = dict(_v(), classification="Likely benign", acmg_classification="Likely benign",
                 classification_basis="ACMG/AMP criteria (automated)", zygosity="heterozygous", criteria=[])
    assert variant_flags(clean, dict(ctx, mane_status="MANE Select")) == []


# ------------------------------------------------------------------ history and re-analysis
def _hbb_patients():
    return [{"id": "P1", "sex": "female", "query": HBB_CDS[:19] + "W" + HBB_CDS[20:]},
            {"id": "P2", "sex": "male", "query": HBB_CDS[:117] + "T" + HBB_CDS[118:]}]


def test_history_flags_reclassification_and_reanalyse(tmp_path):
    ex = write_examples(str(tmp_path / "in"))
    ann = json.load(open(ex["annotation"]))
    out = tmp_path / "out"
    s1 = run_cohort(_hbb_patients(), ex["reference_dna"], str(out), annotation=ann, online=False, run_name="r1")
    hist = out / "variant_history.jsonl"
    lines = [json.loads(x) for x in hist.read_text().splitlines()]
    assert {e["patient"] for e in lines} == {"P1", "P2"} and all(e["key"] and e["classification"] for e in lines)
    rows = list(csv.DictReader(open(out / "r1" / "cohort_summary.tsv"), delimiter="\t"))
    assert all(r["change_since_last_analysis"] == "first analysis" for r in rows if r["hgvs_c"])
    assert s1["settings"]["references"] and (out / "r1" / "P1" / "inputs" / "query.fa").exists()

    # pretend P1's variant had another class last time -> the new run must flag it in red
    lines[0]["classification"] = "Likely benign"
    lines[0]["criteria"] = ["BS1"]
    hist.write_text("".join(json.dumps(e) + "\n" for e in lines))
    s2 = reanalyse_run(str(out / "r1"), str(out))
    assert "reanalysis_r1" in s2["name"]
    folder = out / s2["name"]
    rows = {r["patient_id"]: r for r in csv.DictReader(open(folder / "cohort_summary.tsv"), delimiter="\t")
            if r["hgvs_c"]}
    assert rows["P1"]["change_since_last_analysis"].startswith("CHANGED: Likely benign ->")
    assert "Reclassified since the analysis of" in rows["P1"]["expert_check"]
    assert rows["P2"]["change_since_last_analysis"].startswith("unchanged since")
    rep = (folder / "P1" / "report.html").read_text()
    assert "class='checkbox'" in rep and "Reclassified since" in rep and "Since last analysis" in rep
    assert "&#9888;" in (folder / "cohort_summary.html").read_text()
    md = (folder / "P1" / "clinical_summary.md").read_text()
    assert "\U0001F534" in md


def test_reanalyse_refuses_old_runs(tmp_path):
    d = tmp_path / "old"
    d.mkdir()
    (d / "run_summary.json").write_text(json.dumps({"name": "old", "patients": []}))
    with pytest.raises(ValueError, match="before CLAVAGEN 1.0.3"):
        reanalyse_run(str(d))


def test_benchmark_has_no_history(tmp_path):
    """The benchmark calls the pipeline directly: no history file, flags still counted."""
    from clavagen.benchmark import TSV_COLUMNS
    assert {"grpmax_af", "faf95", "transcript_mane", "expert_check_flags"} <= set(TSV_COLUMNS)


def test_app_flags_js():
    from clavagen.webui import PAGE
    if not shutil.which("node"):
        pytest.skip("node not installed")
    js = "\n".join(re.findall(r"<script>(.*?)</script>", PAGE, re.S))
    fn = re.search(r"const flagsHtml=.*?;\n", js).group(0)
    harness = "const esc=s=>String(s);" + fn + """
console.log(flagsHtml({change:"CHANGED: VUS -> LP (since 2026-01-01)",flags:["Apparently homozygous"]}));"""
    out = subprocess.run(["node", "-e", harness], capture_output=True, text=True, check=True).stdout
    assert out.count('class="check"') == 2 and "Apparently homozygous" in out


def test_svi_ba1_exceptions_built_in():
    from clavagen.acmg import svi_ba1_exceptions
    assert "c.845G>A" in svi_ba1_exceptions("HFE", "NM_000410.4")
    assert svi_ba1_exceptions("HFE", "NM_999999.1") == set()
    ctx = _ctx({"af": 0.06, "grpmax_af": 0.08, "faf95": 0.07}, gene="HFE", transcript="NM_000410.4",
               population={"c.845G>A": {"af": 0.06, "grpmax_af": 0.08, "faf95": 0.07}},
               ba1_exceptions=svi_ba1_exceptions("HFE", "NM_000410.4"))
    v = dict(_v(), hgvs_c="c.845G>A", hgvs_p="p.Cys282Tyr")
    crit = {c.code: c for c in evaluate(v, ctx)}
    assert crit["BA1"].status == "not_met" and "exception" in crit["BA1"].rationale


def test_flag_frequency_vs_reviewed_clinvar():
    from clavagen.review import variant_flags
    v = dict(_v(), classification="Benign", acmg_classification="Benign", classification_basis="ACMG/AMP",
             clinvar_classification="Pathogenic", clinvar_stars=3, zygosity="heterozygous",
             criteria=[{"code": "BA1", "label": "BA1", "status": "met", "source": "automated"}])
    f = " ".join(variant_flags(v, _ctx({"af": 0.06})))
    assert "BA1 (common in the population) contradicts a reviewed ClinVar record" in f

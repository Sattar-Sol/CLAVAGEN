"""Random-variant simulation and scoring."""

import csv
import json
import os

import pytest

from clavagen import online
from clavagen import simulate as sm
from clavagen.online import parse_genbank
from test_online import _genbank


@pytest.fixture
def sim(tmp_path, monkeypatch):
    gb = parse_genbank(_genbank())
    monkeypatch.setattr(online, "fetch_refseq", lambda a: gb)
    rows = sm.simulate(str(tmp_path / "sim"), n=40, genes=["NM_000518"], seed=5)
    (tmp_path / "HBB.fa").write_text(f">NM_000518.5 (HBB) RefSeq\n{gb['seq']}\n")
    return tmp_path, rows, gb


def test_simulated_variants_are_valid_and_varied(sim):
    tmp, rows, gb = sim
    from clavagen.benchmark import apply_c
    assert len(rows) == 40 and len({r["kind"] for r in rows}) >= 8
    for r in rows:
        mut = apply_c(gb["seq"], gb["cds"], r["hgvs_c"])[0]       # every planted HGVS is valid on the transcript
        assert mut != gb["seq"]
    with open(tmp / "sim" / "patients.csv") as fh:
        pts = list(csv.DictReader(fh))
    assert [p["id"] for p in pts] == [r["id"] for r in rows]
    assert open(tmp / "sim" / "references.txt").read().strip() == "NM_000518.5"


def test_analysis_finds_every_planted_variant(sim):
    tmp, rows, _ = sim
    from clavagen.cohort import read_patient_table, run_cohort
    run_cohort(read_patient_table(str(tmp / "sim" / "patients.csv")), [str(tmp / "HBB.fa")], str(tmp / "res"),
               online=False, run_name="r")
    s = sm.score(str(tmp / "sim"), str(tmp / "res" / "r"))
    assert s["found"] == s["exact_hgvs"] == s["zygosity_correct"] == 40 and s["extra_calls"] == 0
    assert os.path.isfile(tmp / "res" / "r" / "simulation_score.md")


def test_score_reports_misses(sim, tmp_path):
    tmp, rows, _ = sim
    # a fake result: first patient called with the wrong variant, second patient not analysed
    res = tmp / "fake"
    for r in rows[2:]:
        d = res / r["id"]
        d.mkdir(parents=True)
        (d / "clinical_summary.json").write_text(json.dumps({"meta": {"patient": {"id": r["id"]}}, "samples": [
            {"variants": [{"hgvs_c": r["hgvs_c"], "zygosity": r["zygosity"]}]}]}))
    d = res / rows[0]["id"]
    d.mkdir()
    (d / "clinical_summary.json").write_text(json.dumps({"meta": {"patient": {"id": rows[0]["id"]}}, "samples": [
        {"variants": [{"hgvs_c": "c.1A>G", "zygosity": "heterozygous"}]}]}))
    s = sm.score(str(tmp / "sim"), str(res))
    assert s["analysed"] == 39 and s["found"] == 38 and s["extra_calls"] == 1
    assert rows[0]["id"] in open(res / "simulation_score.md").read()

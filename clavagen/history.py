"""Classification history: what changed since a variant was last classified.

Every analysis saved by the window or ``clavagen cohort`` appends one line per variant to
``variant_history.jsonl`` in the results folder (the folder that holds the dated run folders). On the next
analysis of the same variant (same transcript, unversioned, and c. change) the new classification is compared
with the previous one: a different class is flagged in red for expert review, with the criteria added and
removed. ``clavagen reanalyse <run folder>`` repeats a saved analysis with today's ClinVar, gnomAD and
in-silico data, so reclassifications can be found by re-running old cases.
"""

from __future__ import annotations

import json
import os

from . import __version__
from .annotation import normalize_hgvs

FILE = "variant_history.jsonl"


def variant_key(v, ctx):
    tx = (ctx.get("transcript") or v.get("ref_id") or "").split(".")[0]
    change = normalize_hgvs(v.get("hgvs_c") or "") or normalize_hgvs(v.get("hgvs_p") or "")
    if not change:
        return None
    return f"{tx or ctx.get('gene') or ''}:{change}"


def load(path):
    out = {}
    if not path or not os.path.isfile(path):
        return out
    with open(path) as fh:
        for line in fh:
            try:
                e = json.loads(line)
            except ValueError:
                continue
            out.setdefault(e.get("key"), []).append(e)
    return out


def _met(v):
    return [c["label"] for c in v.get("criteria", []) if c["status"] == "met"]


def entry(v, ctx, run_name, patient_id, date):
    on = ctx.get("_online") or {}
    return {"key": variant_key(v, ctx), "date": date, "run": run_name, "patient": patient_id,
            "gene": v.get("gene") or ctx.get("gene"), "transcript": ctx.get("transcript"),
            "hgvs_c": v.get("hgvs_c"), "hgvs_p": v.get("hgvs_p"), "classification": v.get("classification"),
            "acmg_classification": v.get("acmg_classification"), "points": v.get("points"), "criteria": _met(v),
            "basis": v.get("classification_basis"), "clavagen": __version__,
            "data": {"online_retrieved": on.get("retrieved"), "population": ctx.get("population_dataset")}}


def compare(samples, hist, run_name, patient_id):
    """Set v['reclassification'] for every variant seen in an earlier run (same patient preferred)."""
    for s in samples:
        ctx = s.get("context") or {}
        for v in s.get("variants", []):
            k = variant_key(v, ctx)
            prev = [e for e in hist.get(k, []) if e.get("run") != run_name]
            if not prev:
                v["reclassification"] = None
                continue
            same = [e for e in prev if e.get("patient") == patient_id]
            p = (same or prev)[-1]
            now, before = _met(v), p.get("criteria") or []
            v["reclassification"] = {
                "previous_class": p.get("classification"), "previous_date": p.get("date") or "",
                "previous_run": p.get("run"), "previous_patient": p.get("patient"),
                "class_changed": p.get("classification") != v.get("classification"),
                "added": [c for c in now if c not in before], "removed": [c for c in before if c not in now]}
    return samples


def change_text(rc, cls):
    if not rc:
        return "first analysis"
    if rc["class_changed"]:
        return f"CHANGED: {rc['previous_class']} -> {cls} (since {rc['previous_date'][:10]})"
    if rc["added"] or rc["removed"]:
        return f"same class; criteria changed since {rc['previous_date'][:10]}"
    return f"unchanged since {rc['previous_date'][:10]}"


def append(path, samples, run_name, patient_id, date):
    with open(path, "a") as fh:
        for s in samples:
            ctx = s.get("context") or {}
            for v in s.get("variants", []):
                e = entry(v, ctx, run_name, patient_id, date)
                if e["key"]:
                    fh.write(json.dumps(e) + "\n")

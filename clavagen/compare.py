"""Change-impact report: compare two runs of the same benchmark (e.g. CLAVAGEN 1.0.3 versus 1.0.4).

    clavagen compare-runs OLD_benchmark_results.tsv NEW_benchmark_results.tsv -o change_impact

Works with ``benchmark_results.tsv`` (ClinGen Evidence Repository benchmark) and with ``giab_variants.tsv``
(real-genome check). Variants are matched by gene, transcript and c. name. Writes ``change_impact.md`` (summary)
and ``changed_variants.tsv`` (every variant whose PM2 status or classification changed).
"""
from __future__ import annotations

import csv
import os
from collections import Counter

from .benchmark import tier


def _read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _codes(s):
    return {c.split("_")[0] for c in (s or "").replace(";", ",").split(",") if c.strip()}


def _is_indel(r):
    h = r.get("hgvs_c") or ""
    return any(k in h for k in ("del", "dup", "ins")) or (r.get("ref") and r.get("alt") and len(r["ref"]) != len(r["alt"]))


def _pm2(r, crit_col):
    """PM2 as applied / needs review / not applied. Older runs (before 1.0.4) record only the criteria applied."""
    st = r.get("pm2_status")
    if st == "needs_review":
        return "needs review"
    if st:
        return "applied" if st == "met" else "not applied"
    return "applied" if "PM2" in _codes(r.get(crit_col)) else "not applied"


def _pct(a, b):
    return f"{a}/{b} ({100 * a / b:.1f}%)" if b else "-"


def _bench_metrics(rows):
    ok = [r for r in rows if r.get("status") == "ok"]
    n = len(ok)
    m = {"n": n,
         "three_tier": sum(tier(r["tool_class"]) == tier(r["expert_class"]) for r in ok),
         "exact": sum(r["tool_class"] == r["expert_class"] for r in ok),
         "critical": sum({tier(r["tool_class"]), tier(r["expert_class"])} == {"P/LP", "B/LB"} for r in ok)}
    for k in ("P/LP", "VUS", "B/LB"):
        tp = sum(tier(r["expert_class"]) == k and tier(r["tool_class"]) == k for r in ok)
        pos = sum(tier(r["expert_class"]) == k for r in ok)
        neg = n - pos
        tn = sum(tier(r["expert_class"]) != k and tier(r["tool_class"]) != k for r in ok)
        m[k] = (tp, pos, tn, neg)
    return m


def compare(old_path, new_path, out_dir):
    old, new = _read(old_path), _read(new_path)
    giab = "found" in (new[0] if new else {}) and "expert_class" not in (new[0] if new else {})
    os.makedirs(out_dir, exist_ok=True)
    if giab:
        key = lambda r: (r.get("sample"), r.get("chrom"), r.get("pos"), r.get("ref"), r.get("alt"))  # noqa: E731
        cls_col, crit_col, ok = "classification", "criteria", lambda r: r.get("found") == "True"  # noqa: E731
    else:
        key = lambda r: (r.get("gene"), (r.get("transcript") or "").split(".")[0], r.get("hgvs_c"))  # noqa: E731
        cls_col, crit_col, ok = "tool_class", "tool_criteria", lambda r: r.get("status") == "ok"  # noqa: E731
    o = {key(r): r for r in old if ok(r)}
    nw = {key(r): r for r in new if ok(r)}
    both = [k for k in nw if k in o]
    changed, pm2_changes, cls_changes = [], Counter(), Counter()
    by_type = Counter()
    for k in both:
        a, b = o[k], nw[k]
        pa, pb = _pm2(a, crit_col), _pm2(b, crit_col)
        ca, cb = a.get(cls_col, ""), b.get(cls_col, "")
        if pa != pb or ca != cb:
            vt = b.get("variant_type") or b.get("consequence") or ""
            ind = "indel" if _is_indel(b) else "SNV"
            if pa != pb:
                pm2_changes[(pa, pb, ind)] += 1
            if ca != cb:
                cls_changes[(ca, cb)] += 1
                by_type[(vt.split(",")[0], ind)] += 1
            row = {"gene": b.get("gene"), "transcript": b.get("transcript") or b.get("mane"), "hgvs_c": b.get("hgvs_c"),
                   "variant_type": vt, "indel": ind, "old_pm2": pa, "new_pm2": pb, "old_class": ca, "new_class": cb,
                   "population_check": b.get("population_check", ""), "gnomad_coverage": b.get("gnomad_coverage", ""),
                   "old_criteria": a.get(crit_col, ""), "new_criteria": b.get(crit_col, "")}
            if not giab:
                row["expert_class"] = b.get("expert_class")
                row["effect"] = ("now agrees (3-tier)" if tier(cb) == tier(b["expert_class"]) != tier(ca) else
                                 "no longer agrees (3-tier)" if tier(ca) == tier(b["expert_class"]) != tier(cb) else
                                 "agreement unchanged")
            else:
                row["sample"] = b.get("sample")
            changed.append(row)
    cols = list(changed[0]) if changed else ["gene", "hgvs_c"]
    with open(os.path.join(out_dir, "changed_variants.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(changed)

    L = ["# Change-impact report", "", f"- Old run: `{os.path.basename(old_path)}`",
         f"- New run: `{os.path.basename(new_path)}`", f"- Variants analysed in both runs: {len(both)}",
         f"- Variants with a changed PM2 status or classification: {len(changed)}", ""]
    if not giab:
        mo, mn = _bench_metrics(list(o[k] for k in both)), _bench_metrics(list(nw[k] for k in both))
        L += ["## Agreement with the expert panels (same variants)", "", "| Measure | Old | New |", "|---|---|---|",
              f"| Three-tier agreement | {_pct(mo['three_tier'], mo['n'])} | {_pct(mn['three_tier'], mn['n'])} |",
              f"| Exact (five-class) agreement | {_pct(mo['exact'], mo['n'])} | {_pct(mn['exact'], mn['n'])} |",
              f"| Critical discordances | {mo['critical']} | {mn['critical']} |"]
        for k in ("P/LP", "VUS", "B/LB"):
            a, b = mo[k], mn[k]
            L.append(f"| {k} sensitivity / specificity | {_pct(a[0], a[1])} / {_pct(a[2], a[3])} | "
                     f"{_pct(b[0], b[1])} / {_pct(b[2], b[3])} |")
        L.append("")
        eff = Counter(r["effect"] for r in changed if r["old_class"] != r["new_class"])
        L += ["## Effect of classification changes on agreement", ""] + \
             [f"- {k}: {v}" for k, v in eff.most_common()] + [""]
    else:
        fo = [r for r in old if r.get("found") == "True"]
        fn = [r for r in new if r.get("found") == "True"]
        plp = lambda rs: sum("pathogenic" in (r.get("classification") or "").lower() and  # noqa: E731
                             "benign" not in (r.get("classification") or "").lower() for r in rs)
        vus = lambda rs: sum((r.get("classification") or "") == "Uncertain significance" for r in rs)  # noqa: E731
        L += ["## Real-genome (GIAB) check", "", "| Measure | Old | New |", "|---|---|---|",
              f"| Variants found | {len(fo)} | {len(fn)} |",
              f"| Classified P/LP | {plp(fo)} | {plp(fn)} |", f"| Classified VUS | {vus(fo)} | {vus(fn)} |", ""]
    L += ["## PM2 status changes", "", "| Old PM2 | New PM2 | Variant | n |", "|---|---|---|---|"]
    L += [f"| {a} | {b} | {t} | {n} |" for (a, b, t), n in pm2_changes.most_common()] or ["| - | - | - | 0 |"]
    L += ["", "## Classification changes", "", "| Old class | New class | n |", "|---|---|---|"]
    L += [f"| {a} | {b} | {n} |" for (a, b), n in cls_changes.most_common()] or ["| - | - | 0 |"]
    L += ["", "### By variant type", "", "| Variant type | SNV/indel | n |", "|---|---|---|"]
    L += [f"| {a} | {b} | {n} |" for (a, b), n in by_type.most_common()] or ["| - | - | 0 |"]
    pcs = Counter(r.get("population_check") or "-" for r in new if ok(r))
    if any(k != "-" for k in pcs):
        L += ["", "## gnomAD absence check in the new run", "", "| Result | n |", "|---|---|"]
        L += [f"| {k} | {v} |" for k, v in pcs.most_common()]
    L += ["", "## Examples (first 15 changed variants)", ""]
    for r in changed[:15]:
        L.append(f"- {r['gene']} {r['hgvs_c']} ({r['indel']}): PM2 {r['old_pm2']} -> {r['new_pm2']}; "
                 f"class {r['old_class']} -> {r['new_class']}"
                 + (f"; {r['population_check']}" if r.get("population_check") else ""))
    L += ["", "Every changed variant is listed in `changed_variants.tsv`. Cases marked *needs_review* should be "
              "checked manually in the gnomAD browser (representation, coverage and allele frequency).", ""]
    with open(os.path.join(out_dir, "change_impact.md"), "w") as fh:
        fh.write("\n".join(L))
    return {"both": len(both), "changed": len(changed), "pm2_changes": dict(pm2_changes),
            "class_changes": dict(cls_changes)}

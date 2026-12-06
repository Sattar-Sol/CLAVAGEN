"""Diagnostic for the CLAVAGEN 1.0.4 gnomAD absence check.

Re-runs the gnomAD check (nothing else) for every benchmark variant whose population_check was
'found_failed_qc' or 'not_verified', and records WHY: which gnomAD quality filters failed, or why the
check could not be completed. Read-only: it does not change any result file.

Run from the CLAVAGEN folder:
    .venv/bin/python diag_popcheck.py benchmark_full_104b/benchmark_results.jsonl
Writes diag_popcheck.tsv next to this script and prints a summary.
"""
import collections
import csv
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # run from anywhere inside CLAVAGEN
from clavagen import online  # noqa: E402

STATUSES = {"found_failed_qc", "not_verified"}


def main(path):
    rows = []
    for line in open(path, encoding="utf-8"):
        r = json.loads(line)
        if r.get("population_check") in STATUSES:
            tx = r.get("lookup_transcript") or r.get("transcript")
            rows.append((f"{tx}:{r['hgvs_c']}", r))
    print(f"{len(rows)} variants to check again")
    out, t0 = [], time.time()
    for i in range(0, len(rows), 20):
        chunk = rows[i:i + 20]
        try:
            res = online.vep_lookup([h for h, _ in chunk])
        except Exception as e:  # noqa: BLE001
            res = {}
            print("  batch failed:", e)
        for h, r in chunk:
            pc = (res.get(h) or {}).get("population_check") or {}
            out.append({"gene": r["gene"], "hgvs": h, "benchmark_status": r.get("population_check"),
                        "status_now": pc.get("status", "no VEP result"), "result_now": pc.get("result", ""),
                        "normalised": pc.get("normalised", ""), "coverage": pc.get("coverage", "")})
        print(f"  {min(i + 20, len(rows))}/{len(rows)}  ({time.time() - t0:.0f} s)")
    with open("diag_popcheck.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print("\nStatus in the benchmark -> status now:")
    for k, v in collections.Counter((o["benchmark_status"], o["status_now"]) for o in out).most_common():
        print(f"  {k[0]:16} -> {k[1]:24} {v}")
    print("\ngnomAD quality filters (found_failed_qc now):")
    filt = collections.Counter()
    for o in out:
        m = re.search(r"quality filters \((.*?)\); frequency", o["result_now"])
        if m:
            filt[m.group(1)] += 1
    for k, v in filt.most_common():
        print(f"  {k:50} {v}")
    print("\nReasons for not_verified now:")
    for k, v in collections.Counter(re.sub(r"\d+", "#", o["result_now"])[:110]
                                    for o in out if o["status_now"] == "not_verified").most_common(10):
        print(f"  {v:4}  {k}")
    print("\nWritten: diag_popcheck.tsv")


if __name__ == "__main__":
    main(sys.argv[1])

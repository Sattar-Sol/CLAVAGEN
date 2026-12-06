"""Sensitivity analysis for the CLAVAGEN manuscript: CLAVAGEN on the variants of the BIAS-2015 benchmark,
with leave-one-out exclusion switched OFF (the tested variant's own ClinVar record and the ClinVar-derived hotspot
and loss-of-function counts are kept, as in the BIAS-2015 benchmark).

The CLAVAGEN code is not changed. The only difference from `clavagen benchmark` is that `exclude_known` is left
empty. ClinVar's reported classification stays switched off (use_clinvar=False), as in the main benchmark.

Run from the CLAVAGEN folder (1.0.3 or later), with its environment active:
    python bias_conditions_run.py erepo.tabbed bias_shared_caids.txt results/bias_conditions
Add --resume to continue an interrupted run.
"""
import sys

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))  # find CLAVAGEN when run from scripts/
from clavagen import __version__
from clavagen.benchmark import load_erepo, run_benchmark



def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 3:
        sys.exit(__doc__)
    erepo, caid_file, out_dir = args
    resume = "--resume" in sys.argv
    caids = {line.strip() for line in open(caid_file) if line.strip()}
    with open(erepo, encoding="utf-8", errors="replace") as fh:
        records, stats = load_erepo(fh.read())
    recs = [r for r in records if r.get("caid") in caids]
    print(f"CLAVAGEN {__version__}: {len(recs)} of {len(caids)} shared variants found in {erepo}.")

    # Leave-one-out OFF: run the normal pipeline but with an empty exclusion set.
    import clavagen.pipeline as pmod
    original = pmod.Pipeline

    class NoLeaveOneOut(original):
        def __init__(self, *a, **kw):
            kw["exclude_known"] = None
            super().__init__(*a, **kw)

    pmod.Pipeline = NoLeaveOneOut
    meta = {"command": " ".join(sys.argv), "condition": "BIAS-2015 variants, leave-one-out OFF",
            "clavagen": __version__}
    summ = run_benchmark(recs, out_dir, max_n=0, resume=resume, meta=meta, figures=False)
    print("\nDone. Upload these two files from", out_dir, ": benchmark_results.tsv and benchmark_summary.json")
    return summ


if __name__ == "__main__":
    main()

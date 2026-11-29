"""Random-variant simulation: does CLAVAGEN find and name every kind of variant?

``simulate`` downloads RefSeq transcripts, plants one random variant per simulated patient (SNVs of every
consequence, deletions, insertions, duplications, delins, exon-boundary, start/stop and UTR changes),
and writes:

    patients.csv        patient table for the app (Import patient list) or ``clavagen cohort``
    sequences.fasta     the same sequences as one multi-FASTA file
    references.txt      the transcripts to add to the reference list
    answer_key.tsv      what was planted (do not look before scoring)

``score`` compares a finished analysis with the answer key: variants found, exact HGVS name, zygosity,
extra calls, and the classification each variant type received.

Variants are placed so that their HGVS description is unambiguous (indels already in their 3'-most
position), so a correct call must reproduce the planted c. description exactly. Indels are planted
homozygous: a consensus sequence cannot show a heterozygous indel (Sanger traces can).
"""

from __future__ import annotations

import csv
import json
import os
import random
from collections import Counter

from .genetic_code import CODON_TABLE

# MANE Select transcripts (unversioned: the current version is downloaded)
DEFAULT_GENES = {"PAH": "NM_000277", "LDLR": "NM_000527", "GCK": "NM_000162", "HBB": "NM_000518",
                 "BRCA1": "NM_007294", "TP53": "NM_000546", "MYH7": "NM_000257", "PTEN": "NM_000314",
                 "RUNX1": "NM_001754", "CFTR": "NM_000492"}

# variant kinds and their share of the simulated set
KINDS = [("missense", 22), ("nonsense", 9), ("synonymous", 12), ("deletion_1", 7), ("deletion_2_3", 7),
         ("insertion", 6), ("duplication", 7), ("delins", 4), ("exon_boundary", 8), ("start_loss", 3),
         ("stop_loss", 3), ("utr5", 5), ("utr3", 7)]
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S", frozenset("AT"): "W",
         frozenset("GT"): "K", frozenset("AC"): "M"}
B = "ACGT"


def c_label(i, cs, ce):
    """0-based transcript index -> c. position (cs/ce 1-based CDS start/end incl. stop)."""
    if i < cs - 1:
        return f"-{cs - 1 - i}"
    if i <= ce - 1:
        return str(i - cs + 2)
    return f"*{i - ce + 1}"


def _plant(gb, kind, rnd):
    """One random variant of ``kind`` -> dict(hgvs_c, mut, start, end, het, ref_base) or None."""
    seq, (cs, ce) = gb["seq"], gb["cds"]
    c0, c1 = cs - 1, ce - 1                         # CDS start/end indices (0-based, inclusive)
    ncod = (ce - cs + 1) // 3
    lab = lambda i: c_label(i, cs, ce)              # noqa: E731

    def snv(i, alts=None):
        alt = rnd.choice([b for b in (alts or B) if b != seq[i]])
        return {"hgvs_c": f"c.{lab(i)}{seq[i]}>{alt}", "mut": seq[:i] + alt + seq[i + 1:], "start": i, "end": i + 1,
                "het": rnd.random() < 0.5, "alt": alt, "i": i}

    if kind in ("missense", "nonsense", "synonymous"):
        for _ in range(500):
            k = rnd.randrange(2, ncod - 2)
            p = c0 + 3 * k
            cod = seq[p:p + 3]
            pos = rnd.randrange(3)
            alt = rnd.choice([b for b in B if b != cod[pos]])
            new = cod[:pos] + alt + cod[pos + 1:]
            a, b = CODON_TABLE.get(cod), CODON_TABLE.get(new)
            if not a or not b or a == "*":
                continue
            if (kind == "missense" and b not in (a, "*")) or (kind == "nonsense" and b == "*") or \
                    (kind == "synonymous" and b == a):
                v = snv(p + pos, alt)
                return v
        return None
    if kind == "start_loss":
        return snv(c0 + rnd.randrange(3))
    if kind == "stop_loss":
        for _ in range(50):
            pos = rnd.randrange(3)
            alt = rnd.choice([b for b in B if b != seq[c1 - 2 + pos]])
            new = seq[c1 - 2:c1 - 2 + pos] + alt + seq[c1 - 1 + pos:c1 + 1]
            if CODON_TABLE.get(new) != "*":
                return snv(c1 - 2 + pos, alt)
        return None
    if kind == "exon_boundary":
        bounds = [b for b in (gb.get("exon_boundaries_c") or []) if 3 < b < (ce - cs + 1) - 3]
        if not bounds:
            return None
        b = rnd.choice(bounds)                          # last c. base of an exon
        return snv(c0 + b - 1 + rnd.choice((0, 1)))     # that base, or the first base of the next exon
    if kind == "utr5":
        if c0 < 5:
            return None
        return snv(rnd.randrange(max(0, c0 - 100), c0 - 1))
    if kind == "utr3":
        if len(seq) - c1 < 6:
            return None
        return snv(rnd.randrange(c1 + 2, min(len(seq) - 3, c1 + 100)))
    # indels inside the CDS, away from start and stop; placed in their 3'-most (HGVS) position
    for _ in range(500):
        i = rnd.randrange(c0 + 9, c1 - 12)
        if kind in ("deletion_1", "deletion_2_3"):
            L = 1 if kind == "deletion_1" else rnd.choice((2, 3))
            j = i + L - 1
            if seq[j + 1] == seq[i]:                    # could shift right -> not the HGVS position
                continue
            h = f"c.{lab(i)}del" if L == 1 else f"c.{lab(i)}_{lab(j)}del"
            return {"hgvs_c": h, "mut": seq[:i] + seq[j + 1:], "start": i, "end": j + 1, "het": False}
        if kind == "duplication":
            L = rnd.choice((1, 2, 3))
            j = i + L - 1
            if seq[j + 1] == seq[i]:
                continue
            h = f"c.{lab(i)}dup" if L == 1 else f"c.{lab(i)}_{lab(j)}dup"
            return {"hgvs_c": h, "mut": seq[:j + 1] + seq[i:j + 1] + seq[j + 1:], "start": i, "end": j + 1, "het": False}
        if kind == "insertion":
            L = rnd.choice((1, 2, 3))
            X = "".join(rnd.choice(B) for _ in range(L))
            if X[0] == seq[i + 1] or X == seq[i - L + 1:i + 1] or X[-1] == seq[i]:
                continue                                # would be a dup, or could shift
            return {"hgvs_c": f"c.{lab(i)}_{lab(i + 1)}ins{X}", "mut": seq[:i + 1] + X + seq[i + 1:],
                    "start": i, "end": i + 1, "het": False}
        if kind == "delins":
            X = "".join(rnd.choice([b for b in B if b != seq[i + t]]) for t in range(2))
            return {"hgvs_c": f"c.{lab(i)}_{lab(i + 1)}delins{X}", "mut": seq[:i] + X + seq[i + 2:],
                    "start": i, "end": i + 2, "het": False}
    return None


def simulate(out_dir, n=100, genes=None, seed=1, flank=200, log=None):
    """Write a simulated cohort (see module docstring). Returns the answer-key rows."""
    from .online import fetch_refseq
    log = log or (lambda *_: None)
    genes = genes or list(DEFAULT_GENES)
    txs = []
    for g in genes:
        acc = DEFAULT_GENES.get(g.upper(), g)
        if not acc.upper().startswith(("NM_", "NR_")):
            raise ValueError(f"Unknown gene {g}: give a RefSeq accession (e.g. NM_000277) instead.")
        gb = fetch_refseq(acc)
        if not gb.get("cds"):
            raise ValueError(f"{acc}: no CDS in the RefSeq record")
        txs.append(gb)
        log(f"{gb.get('gene')} {gb['transcript']}: {len(gb['seq'])} nt, CDS {gb['cds'][0]}-{gb['cds'][1]}")
    rnd = random.Random(seed)
    weights = [w for _, w in KINDS]
    kinds = [k for k, _ in KINDS]
    os.makedirs(out_dir, exist_ok=True)
    rows, fasta = [], []
    tries = 0
    while len(rows) < n and tries < n * 50:
        tries += 1
        gb = txs[len(rows) % len(txs)] if rnd.random() < 0.5 else rnd.choice(txs)
        kind = rnd.choices(kinds, weights)[0]
        v = _plant(gb, kind, rnd)
        if not v or any(r["transcript"] == gb["transcript"] and r["hgvs_c"] == v["hgvs_c"] for r in rows):
            continue
        mut = v["mut"]
        if v["het"]:
            mut = mut[:v["i"]] + IUPAC[frozenset(gb["seq"][v["i"]] + v["alt"])] + mut[v["i"] + 1:]
        grow = len(mut) - len(gb["seq"])
        lo, hi = max(0, v["start"] - flank), min(len(mut), v["end"] + max(0, grow) + flank)
        pid = f"SIM{len(rows) + 1:03d}"
        q = mut[lo:hi]
        rows.append({"id": pid, "gene": gb.get("gene") or "", "transcript": gb["transcript"], "kind": kind,
                     "hgvs_c": v["hgvs_c"], "zygosity": "heterozygous" if v["het"] else "homozygous",
                     "query_start": lo + 1, "query_length": len(q), "sequence": q})
        fasta.append(f">{pid}\n" + "\n".join(q[i:i + 70] for i in range(0, len(q), 70)))
    with open(os.path.join(out_dir, "patients.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "sex", "age", "indication", "phenotypes", "evidence", "query"])
        for r in rows:
            w.writerow([r["id"], "", "", "Simulated variant (test)", "", "", r["sequence"]])
    with open(os.path.join(out_dir, "sequences.fasta"), "w") as fh:
        fh.write("\n".join(fasta) + "\n")
    with open(os.path.join(out_dir, "references.txt"), "w") as fh:
        fh.write("\n".join(sorted({r["transcript"] for r in rows})) + "\n")
    with open(os.path.join(out_dir, "answer_key.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        cols = ["id", "gene", "transcript", "kind", "hgvs_c", "zygosity", "query_start", "query_length"]
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])
    with open(os.path.join(out_dir, "transcripts.json"), "w") as fh:
        json.dump({gb["transcript"]: {"seq": gb["seq"], "cds": gb["cds"], "gene": gb.get("gene")} for gb in txs}, fh)
    log(f"{len(rows)} simulated patients written to {out_dir} (seed {seed}).")
    return rows


# ------------------------------------------------------------------ scoring
def _called(results_dir):
    """{patient id: [variant dict, ...]} from a cohort/app results folder (clinical_summary.json per patient)."""
    out = {}
    for root, _, files in os.walk(results_dir):
        if "clinical_summary.json" not in files:
            continue
        with open(os.path.join(root, "clinical_summary.json")) as fh:
            js = json.load(fh)
        pid = ((js.get("meta") or {}).get("patient") or {}).get("id") or os.path.basename(root)
        vs = out.setdefault(pid, [])
        for s in js.get("samples", []):
            for v in s.get("variants", []):
                vs.append(dict(v, _reference=s.get("reference_id") or s.get("reference", "")))
    return out


def score(sim_dir, results_dir):
    """Compare a finished analysis with the answer key. Returns the summary dict and writes
    simulation_score.tsv and simulation_score.md into ``results_dir``."""
    from .annotation import normalize_hgvs
    from .benchmark import apply_c
    with open(os.path.join(sim_dir, "answer_key.tsv")) as fh:
        key = list(csv.DictReader(fh, delimiter="\t"))
    tx = json.load(open(os.path.join(sim_dir, "transcripts.json")))
    called = _called(results_dir)
    rows = []
    for k in key:
        vs = called.get(k["id"])
        r = dict(k, analysed=vs is not None, found=False, exact=False, zygosity_ok=False, called_hgvs="",
                 called_zygosity="", consequence="", classification="", extra_calls=0)
        if vs is not None:
            t = tx[k["transcript"]]
            want = apply_c(t["seq"], t["cds"], k["hgvs_c"])[0]
            for v in vs:
                h = v.get("hgvs_c") or ""
                same = normalize_hgvs(h) == normalize_hgvs(k["hgvs_c"])
                if not same and h:
                    try:
                        same = apply_c(t["seq"], t["cds"], h)[0] == want
                    except Exception:
                        same = False
                if same and not r["found"]:
                    z = (v.get("zygosity") or "").lower()
                    r.update(found=True, exact=normalize_hgvs(h) == normalize_hgvs(k["hgvs_c"]), called_hgvs=h,
                             called_zygosity=v.get("zygosity", ""), consequence=v.get("consequence", ""),
                             classification=v.get("classification", ""),
                             zygosity_ok=(k["zygosity"] == "heterozygous") == z.startswith("het"))
            r["extra_calls"] = len(vs) - (1 if r["found"] else 0)
        rows.append(r)
    n = len(rows)
    an = [r for r in rows if r["analysed"]]
    summ = {"planted": n, "analysed": len(an), "found": sum(r["found"] for r in an),
            "exact_hgvs": sum(r["exact"] for r in an), "zygosity_correct": sum(r["zygosity_ok"] for r in an if r["found"]),
            "extra_calls": sum(r["extra_calls"] for r in an),
            "by_kind": {}, "classification_by_kind": {}}
    for kind, _ in KINDS:
        ks = [r for r in an if r["kind"] == kind]
        if ks:
            summ["by_kind"][kind] = {"n": len(ks), "found": sum(r["found"] for r in ks),
                                     "exact": sum(r["exact"] for r in ks),
                                     "zygosity_ok": sum(r["zygosity_ok"] for r in ks if r["found"])}
            summ["classification_by_kind"][kind] = dict(Counter(r["classification"] or "-" for r in ks))
    cols = ["id", "gene", "transcript", "kind", "hgvs_c", "called_hgvs", "found", "exact", "zygosity",
            "called_zygosity", "zygosity_ok", "consequence", "classification", "extra_calls", "analysed"]
    with open(os.path.join(results_dir, "simulation_score.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])
    pc = lambda a, b: f"{a}/{b} ({100 * a / b:.0f}%)" if b else "-"   # noqa: E731
    L = ["# Simulation score", "",
         f"Planted variants: {n}; analysed: {len(an)}.", "",
         "| Measure | Result |", "|---|---|",
         f"| Variant found | {pc(summ['found'], len(an))} |",
         f"| Exact HGVS name | {pc(summ['exact_hgvs'], len(an))} |",
         f"| Zygosity correct (found variants) | {pc(summ['zygosity_correct'], summ['found'])} |",
         f"| Extra calls (not planted) | {summ['extra_calls']} |", "",
         "| Variant kind | n | Found | Exact HGVS | Classifications |", "|---|---|---|---|---|"]
    for kind, d in summ["by_kind"].items():
        cl = ", ".join(f"{c}: {m}" for c, m in sorted(summ["classification_by_kind"][kind].items()))
        L.append(f"| {kind} | {d['n']} | {d['found']} | {d['exact']} | {cl} |")
    misses = [r for r in an if not r["exact"]]
    if misses:
        L += ["", "## Not found or named differently", "", "| Patient | Planted | Called |", "|---|---|---|"]
        L += [f"| {r['id']} | {r['transcript']}:{r['hgvs_c']} | {r['called_hgvs'] or '-'} |" for r in misses]
    with open(os.path.join(results_dir, "simulation_score.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    return summ

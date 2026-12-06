"""Real-genome check of CLAVAGEN variant calling (not part of the manuscript yet).

Uses Genome in a Bottle (GIAB) v4.2.1 benchmark calls for real people as the answer key. For each gene, the
MANE Select RefSeq transcript is taken, the person's real exonic variants (from the GIAB benchmark VCF, inside
the GIAB benchmark regions) are placed into it - heterozygous SNVs as IUPAC codes, as in the simulation - and
each cluster of nearby variants becomes one "patient" sequence of a few hundred bases. CLAVAGEN then
analyses every sequence and its calls are compared with the GIAB calls.

Run from the CLAVAGEN folder (1.0.3 or later) with its environment active:
    python giab_check.py OUTPUT_FOLDER  SAMPLE1.vcf.gz SAMPLE1.bed  [SAMPLE2.vcf.gz SAMPLE2.bed ...]
Add --genes=PAH,HBB,... to limit the genes (default: the 139 genes of the main benchmark).
"""
import csv
import gzip
import json
import os
import re
import sys
import time
import urllib.parse

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))  # find CLAVAGEN when run from scripts/
from clavagen import __version__
from clavagen.annotation import normalize_hgvs
from clavagen.benchmark import apply_c
from clavagen.online import LOOKUP, VEP, _q, fetch_refseq, http, parse_mane
from clavagen.pipeline import Pipeline
from clavagen.simulate import IUPAC

GENES = ("ABCA4,ABCD1,ACADVL,ACTA1,ACTC1,ACVRL1,ADA,AIPL1,AKT3,ANO5,APC,ATM,BMPR2,BRAF,BRCA1,BRCA2,CAPN3,CDH1,"
         "CDH23,CDKL5,CEP290,COCH,CTLA4,CYP1B1,DCLRE1C,DDC,DDX41,DICER1,DLG4,DNAH5,DNM2,DYSF,ENG,ETHE1,F8,F9,FBN1,"
         "FOXG1,FOXN1,GAA,GALT,GAMT,GATM,GCK,GFAP,GJB2,GP1BA,GP1BB,GP9,GUCY2D,HBA2,HBB,HNF1A,HNF4A,HRAS,IDUA,IL2RG,"
         "IL7R,ITGA2B,ITGB3,JAK3,KCNQ1,KCNQ4,KLLN,KRAS,LDLR,LRRC56,LZTR1,MAP2K1,MAP2K2,MECP2,MLH1,MRAS,MSH2,MSH6,"
         "MTM1,MTOR,MYBPC3,MYH7,MYL2,MYL3,MYO15A,MYO6,MYO7A,MYOC,NEB,NF1,NRAS,OTC,OTOF,PAH,PALB2,PAX6,PDHA1,PIK3CA,"
         "PIK3CD,PIK3R1,PIK3R2,PMS2,POLG,PPP1CB,PTEN,PTPN11,RAF1,RAG1,RAG2,RIT1,RPE65,RPGR,RRAS2,RS1,RUNX1,RYR1,"
         "SCN1A,SCN2A,SCN3A,SCN8A,SERPINC1,SGCA,SGCB,SGCD,SGCG,SHOC2,SLC26A4,SLC6A8,SLC9A6,SOS1,SOS2,TCF4,TECTA,"
         "TNNI3,TNNT2,TP53,TPM1,UBE3A,USH2A,VHL,VWF").split(",")
FLANK = 150          # bases either side of a variant cluster
JOIN = 250           # variants closer than this go into the same sequence
INTRONIC = re.compile(r"\d[+-]\d")


def log(*a):
    print(*a, flush=True)


def gene_info(gene):
    js = http(LOOKUP + urllib.parse.quote(gene) + "?" + _q({"expand": 1, "mane": 1, "content-type": "application/json"}))
    mane = parse_mane(js).get("select")
    base = (mane or "").split(".")[0]

    def has_match(o):
        if isinstance(o, dict):
            if str(o.get("refseq_match", "")).split(".")[0] == base and base:
                return True
            return any(has_match(x) for x in o.values())
        if isinstance(o, list):
            return any(has_match(x) for x in o)
        return False

    txs = js.get("Transcript") or []
    t = next((t for t in txs if has_match(t)), None) or next((t for t in txs if t.get("is_canonical")), None)
    exons = sorted((int(e["start"]), int(e["end"])) for e in (t or {}).get("Exon", []))
    return {"gene": gene, "chrom": str(js["seq_region_name"]), "start": int(js["start"]), "end": int(js["end"]),
            "mane": mane, "exons": exons}


def open_text(path):
    """Open plain or gzip-compressed text (Safari often unpacks .gz downloads but keeps the name)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def read_bed(path, spans):
    out = {}
    with open_text(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 3 or f[0].startswith(("#", "track")):
                continue
            c = f[0].replace("chr", "")
            if c not in spans:
                continue
            a, b = int(f[1]) + 1, int(f[2])                                  # 1-based, inclusive
            if any(a <= e and b >= s for s, e, _ in spans[c]):               # keep only regions in the genes
                out.setdefault(c, []).append((a, b))
    for c in out:
        out[c].sort()
    return out


def in_bed(bed, c, pos):
    import bisect
    iv = bed.get(c, [])
    k = bisect.bisect_right(iv, (pos, float("inf"))) - 1
    return k >= 0 and iv[k][0] <= pos <= iv[k][1]


def read_vcf(path, spans, bed):
    """Variants of one person inside the gene spans and the benchmark regions: list of dicts."""
    out = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 10)
            c, pos = f[0].replace("chr", ""), int(f[1])
            if c not in spans or not any(a <= pos <= b for a, b, _ in spans[c]):
                continue
            if not in_bed(bed, c, pos):
                continue
            gt = f[9].split(":")[f[8].split(":").index("GT")].replace("|", "/")
            alts = f[4].split(",")
            if gt in ("0/1", "1/0"):
                zyg = "heterozygous"
            elif gt == "1/1":
                zyg = "homozygous"
            else:
                out.append({"chrom": c, "pos": pos, "ref": f[3], "alt": f[4], "zyg": "other " + gt, "skip": "multi-allelic or unusual genotype"})
                continue
            out.append({"chrom": c, "pos": pos, "ref": f[3], "alt": alts[0], "zyg": zyg})
    return out


def to_c(variants):
    """Add the c. name on the MANE transcript (Ensembl VEP, refseq=1, hgvs=1)."""
    todo = {}
    for v in variants:
        if v.get("skip"):
            continue
        todo.setdefault(f"{v['chrom']} {v['pos']} . {v['ref']} {v['alt']} . . .", []).append(v)
    keys = list(todo)
    url = VEP.replace("/hgvs", "/region") + "?" + _q({"refseq": 1, "hgvs": 1, "content-type": "application/json"})

    def ask(chunk):
        """POST a batch; if Ensembl rejects it (HTTP 400), split it to find and skip the variant(s) it rejects."""
        try:
            return http(url, data={"variants": chunk}, timeout=120) or []
        except Exception as e:
            if "400" not in str(e):
                raise
            if len(chunk) == 1:
                for v in todo[chunk[0]]:
                    v["skip"] = "rejected by Ensembl VEP"
                return []
            h = len(chunk) // 2
            return ask(chunk[:h]) + ask(chunk[h:])

    for i in range(0, len(keys), 100):
        log(f"    naming variants with Ensembl VEP: {min(i + 100, len(keys))}/{len(keys)}")
        js = ask(keys[i:i + 100])
        for rec in js:
            for v in todo.get(rec.get("input", ""), []):
                base = v["mane"].split(".")[0]
                for t in rec.get("transcript_consequences") or []:
                    if str(t.get("transcript_id", "")).split(".")[0] == base and t.get("hgvsc"):
                        v["hgvs_c"] = t["hgvsc"].split(":", 1)[1]
                        v["consequence"] = ",".join(t.get("consequence_terms") or [])
                        break
    for v in variants:
        if v.get("skip"):
            continue
        if not v.get("hgvs_c"):
            v["skip"] = "not on the MANE transcript (intergenic or other transcript)"
        elif INTRONIC.search(v["hgvs_c"]):
            v["skip"] = "intronic"


def build_sequences(sample, gb, variants):
    """Group a person's exonic variants on one transcript into sequences. Returns list of patient dicts."""
    seq, cds = gb["seq"], gb["cds"]
    ok = []
    for v in variants:
        if v.get("skip"):
            continue
        try:
            mut, s0, e0 = apply_c(seq, cds, v["hgvs_c"])
            v["i0"], v["i1"], v["single"] = s0, e0, mut
            ok.append(v)
        except ValueError as e:
            v["skip"] = f"not placeable on the transcript ({str(e)[:60]})"
    ok.sort(key=lambda v: v["i0"])
    groups, cur = [], []
    for v in ok:
        if cur and v["i0"] - cur[-1]["i1"] > JOIN:
            groups.append(cur)
            cur = []
        cur.append(v)
    if cur:
        groups.append(cur)
    pts = []
    for k, grp in enumerate(groups, 1):
        het_indel = [v for v in grp if v["zyg"] == "heterozygous" and not re.search(r"\d[ACGT]>[ACGT]$", v["hgvs_c"])]
        if het_indel:
            for v in grp:
                v["skip"] = "in a sequence with a heterozygous insertion/deletion (cannot be written as one sequence)"
            continue
        mut = seq
        for v in sorted(grp, key=lambda v: v["i0"], reverse=True):
            if v["zyg"] == "heterozygous":
                i = v["i0"]
                mut = mut[:i] + IUPAC[frozenset(seq[i] + v["single"][i])] + mut[i + 1:]
            else:
                mut = apply_c(mut, cds, v["hgvs_c"])[0]
        lo = max(0, grp[0]["i0"] - FLANK)
        hi = min(len(mut), grp[-1]["i1"] + (len(mut) - len(seq)) + FLANK)
        pts.append({"id": f"{sample}_{gb.get('gene')}_{k}", "sample": sample, "gene": gb.get("gene"),
                    "transcript": gb["transcript"], "query": mut[lo:hi], "truth": grp})
    return pts


def same_change(gb, a, b):
    try:
        return apply_c(gb["seq"], gb["cds"], a)[0] == apply_c(gb["seq"], gb["cds"], b)[0]
    except ValueError:
        return False


def genomic_pos(hgvs):
    try:
        js = http(VEP + "/" + urllib.parse.quote(hgvs) + "?" + _q({"refseq": 1, "content-type": "application/json"}))
        r = js[0]
        return str(r["seq_region_name"]), int(r["start"])
    except Exception:
        return None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    genes = GENES
    for a in sys.argv[1:]:
        if a.startswith("--genes="):
            genes = [g.strip().upper() for g in a.split("=", 1)[1].split(",") if g.strip()]
    if len(args) < 3 or len(args[1:]) % 2:
        sys.exit(__doc__)
    out = args[0]
    pairs = [(args[i], args[i + 1]) for i in range(1, len(args), 2)]
    os.makedirs(out, exist_ok=True)
    ref_dir = os.path.join(out, "references")
    os.makedirs(ref_dir, exist_ok=True)
    log(f"CLAVAGEN {__version__}: real-genome check, {len(genes)} genes, {len(pairs)} GIAB sample(s).")

    info, txs = {}, {}
    for g in genes:
        try:
            gi = gene_info(g)
            if not gi["mane"]:
                raise ValueError("no MANE Select transcript")
            gb = fetch_refseq(gi["mane"])
            if not gb.get("cds"):
                raise ValueError("no CDS")
            info[g], txs[g] = gi, gb
            with open(os.path.join(ref_dir, f"{gb['transcript']}.fa"), "w") as fh:
                fh.write(f">{gb['transcript']} ({g}) RefSeq\n{gb['seq']}\n")
        except Exception as e:
            log(f"  {g}: skipped ({str(e)[:80]})")
    spans = {}
    for g, gi in info.items():   # exons of the MANE transcript (a few bases of padding); whole gene if unknown
        for a, b in gi["exons"] or [(gi["start"], gi["end"])]:
            spans.setdefault(gi["chrom"], []).append((a - 5, b + 5, g))
    log(f"{len(info)} genes ready.")

    rows, patients, beds = [], [], {}
    for vcf, bedp in pairs:
        sample = re.split(r"[_.]", os.path.basename(vcf))[0]
        log(f"Reading {sample} ...")
        bed = read_bed(bedp, spans)
        beds[sample] = bed
        vs = read_vcf(vcf, spans, bed)
        for v in vs:
            v["sample"] = sample
            v["gene"] = next(g for a, b, g in spans[v["chrom"]] if a <= v["pos"] <= b)
            v["mane"] = info[v["gene"]]["mane"]
        to_c(vs)
        for g in info:
            pts = build_sequences(sample, txs[g], [v for v in vs if v["gene"] == g])
            patients += pts
        rows += vs
        log(f"  {len(vs)} variants in the genes, {sum(1 for v in vs if not v.get('skip'))} exonic and usable.")

    log(f"Analysing {len(patients)} sequences ...")
    cache, res_rows, extra_rows = {}, [], []
    t0 = time.time()
    for n, p in enumerate(patients, 1):
        gb = txs[p["gene"]]
        try:
            pl = Pipeline([f"{p['id']}={p['query']}"], [os.path.join(ref_dir, f"{gb['transcript']}.fa")], gene=p["gene"],
                          online=True, auto_cache=cache, log=lambda *_: None)
            calls = pl.run()["samples"][0]["variants"]
            err = ""
        except Exception as e:
            calls, err = [], str(e)[:150]
        used = set()
        for v in p["truth"]:
            v["analysed"] = not err
            v["error"] = err
            hit = None
            for k, c in enumerate(calls):
                if k not in used and normalize_hgvs(c.get("hgvs_c", "")) == normalize_hgvs(v["hgvs_c"]):
                    hit, v["exact"] = k, True
                    break
            if hit is None:
                for k, c in enumerate(calls):
                    if k not in used and c.get("hgvs_c") and v["zyg"] == "homozygous" and same_change(gb, c["hgvs_c"], v["hgvs_c"]):
                        hit, v["exact"] = k, False
                        break
            v["found"] = hit is not None
            if hit is not None:
                used.add(hit)
                c = calls[hit]
                z = (c.get("zygosity") or "").lower()
                v.update(called_hgvs=c.get("hgvs_c", ""), called_zygosity=c.get("zygosity", ""),
                         zygosity_ok=(v["zyg"] == "heterozygous") == z.startswith("het"),
                         classification=c.get("classification", ""),
                         acmg_classification=c.get("acmg_classification", c.get("classification", "")),
                         criteria=" ".join(c.get("criteria_met") or []),
                         clinvar=((c.get("clinvar_match") or {}).get("classification") or ""),
                         pm2_status=next((x.get("status") for x in c.get("criteria") or [] if x.get("code") == "PM2"), ""),
                         population_check=(c.get("population_check") or {}).get("status", ""),
                         gnomad_coverage=(c.get("population_check") or {}).get("coverage", ""))
        for k, c in enumerate(calls):
            if k in used:
                continue
            gp = genomic_pos(f"{gb['transcript']}:{c.get('hgvs_c', '')}") if c.get("hgvs_c") else None
            bed_note = ""
            if gp:
                bed_note = ("inside GIAB benchmark region" if in_bed(beds[p["sample"]], *gp)
                            else "outside GIAB benchmark region")
            extra_rows.append({"sequence": p["id"], "sample": p["sample"], "gene": p["gene"], "transcript": gb["transcript"],
                               "called_hgvs": c.get("hgvs_c", ""), "called_zygosity": c.get("zygosity", ""),
                               "classification": c.get("classification", ""), "genomic": f"{gp[0]}:{gp[1]}" if gp else "",
                               "note": bed_note})
        if n % 10 == 0 or n == len(patients):
            log(f"  {n}/{len(patients)} sequences ({(time.time() - t0) / 60:.1f} min)")

    cols = ["sample", "gene", "chrom", "pos", "ref", "alt", "zyg", "mane", "hgvs_c", "consequence", "skip", "analysed",
            "found", "exact", "called_hgvs", "called_zygosity", "zygosity_ok", "classification", "acmg_classification",
            "criteria", "clinvar", "pm2_status", "population_check", "gnomad_coverage", "error"]
    with open(os.path.join(out, "giab_variants.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(out, "giab_extra_calls.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["sequence", "sample", "gene", "transcript", "called_hgvs", "called_zygosity",
                                "classification", "genomic", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(extra_rows)
    tested = [v for v in rows if not v.get("skip") and v.get("analysed")]
    found = [v for v in tested if v.get("found")]
    summ = {"clavagen": __version__, "samples": [re.split(r"[_.]", os.path.basename(v))[0] for v, _ in pairs],
            "genes": len(info), "sequences": len(patients), "variants_in_genes": len(rows),
            "tested": len(tested), "found": len(found), "exact_hgvs": sum(1 for v in found if v.get("exact")),
            "zygosity_correct": sum(1 for v in found if v.get("zygosity_ok")),
            "heterozygous_tested": sum(1 for v in tested if v["zyg"] == "heterozygous"),
            "extra_calls": len(extra_rows),
            "extra_calls_inside_benchmark": sum(1 for r in extra_rows if r["note"] == "inside GIAB benchmark region"),
            "skipped": {}, "classes": {}}
    for v in rows:
        if v.get("skip"):
            k = v["skip"].split(" (")[0]
            summ["skipped"][k] = summ["skipped"].get(k, 0) + 1
    for v in found:
        summ["classes"][v.get("classification") or "?"] = summ["classes"].get(v.get("classification") or "?", 0) + 1
    with open(os.path.join(out, "giab_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=2)
    pc = lambda a, b: f"{a}/{b} ({100 * a / b:.1f}%)" if b else "-"  # noqa: E731
    log("\nResults")
    log(f"  Exonic variants tested:      {summ['tested']} ({summ['heterozygous_tested']} heterozygous)")
    log(f"  Found:                       {pc(summ['found'], summ['tested'])}")
    log(f"  Exact HGVS name:             {pc(summ['exact_hgvs'], summ['found'])}")
    log(f"  Zygosity correct:            {pc(summ['zygosity_correct'], summ['found'])}")
    log(f"  Extra calls:                 {summ['extra_calls']} ({summ['extra_calls_inside_benchmark']} inside GIAB benchmark regions)")
    log(f"  Classifications of found variants: {summ['classes']}")
    log(f"\nUpload from {out}: giab_summary.json, giab_variants.tsv and giab_extra_calls.tsv")


if __name__ == "__main__":
    main()

"""Points that a clinical genetics specialist should check before reporting ("expert check").

Every flag is a short sentence saying what to check and why. They are collected per variant
(``v["review_flags"]``) and per sample (``sample["clinical"]["review_flags"]``) and shown in red in the
report, the clinical summary, the cohort summary and the application window.
"""

from __future__ import annotations

from .annotation import normalize_hgvs

COMPUTABLE = ("PVS1", "PM2", "BA1", "BS1", "PP3", "BP4")


def _met(v, *codes):
    return [c for c in v.get("criteria", []) if c["status"] == "met" and c["code"] in codes]


def variant_flags(v, ctx, patient=None):
    """List of expert-check sentences for one classified variant."""
    out = []
    online = ctx.get("_online") is not None
    cls = v.get("classification", "")
    relevant = cls in ("Pathogenic", "Likely pathogenic", "Uncertain significance")

    # ---- transcript (MANE)
    if online and ctx.get("transcript") and ctx.get("mane_status") in ("not MANE", "unknown"):
        out.append(f"Transcript: {ctx.get('mane_note')}")

    # ---- population data
    key = normalize_hgvs(v.get("hgvs_c") or "")
    if key and key in set(ctx.get("population_unresolved") or ()):
        out.append("gnomAD lookup failed for this variant, so PM2/BA1/BS1 were not evaluated: check the frequency "
                   "in the gnomAD browser.")
    # 1.0.4: PM2 and the gnomAD absence check
    pm2 = next((c for c in v.get("criteria") or [] if c.get("code") == "PM2"), None)
    pcs = (v.get("population_check") or {}).get("status")
    if pm2 and pm2.get("status") == "needs_review" and pcs == "found_failed_qc":
        out.append("PM2 needs review: the variant is in gnomAD only as a call that failed gnomAD quality filters. "
                   "Check it in the gnomAD browser before deciding on PM2, BS1 or BA1.")
    elif pm2 and pm2.get("status") == "needs_review":
        out.append("PM2 needs review: the variant was not detected in gnomAD, but coverage at this position is "
                   "limited. Confirm in the gnomAD browser and apply PM2 manually if justified.")
    elif pm2 and pm2.get("status") == "met" and pcs in ("absent_coverage_unknown", "not_verified"):
        out.append("PM2 assessment may be affected by variant representation or population database coverage. "
                   "Review the normalised variant and database evidence before clinical use.")
    if v.get("conflict_label"):
        out.append(v["conflict_label"])
    ben = _met(v, "BA1", "BS1")
    if ben and v.get("faf95") is None and v.get("grpmax_af") is not None:
        out.append(f"{ben[0]['code']} is based on the grpmax allele frequency because the filtering allele frequency "
                   f"(FAF95) was not available ({v.get('faf_note') or 'not looked up'}): confirm FAF95 in the gnomAD "
                   "browser.")
    if (ben or _met(v, "PM2")) and v.get("population_af") is not None and v.get("grpmax_af") is None:
        out.append("Per-population gnomAD frequencies were not available; the overall allele frequency was used for "
                   "PM2/BA1/BS1: check the population frequencies in the gnomAD browser.")
    cv = (v.get("clinvar_classification") or "").lower()
    if ben and (v.get("clinvar_stars") or 0) >= 2 and ("pathogenic" in cv and "conflicting" not in cv) \
            and not cv.startswith("benign") and "likely benign" not in cv:
        out.append(f"{ben[0]['code']} (common in the population) contradicts a reviewed ClinVar record "
                   f"({v.get('clinvar_classification')}, {v.get('clinvar_stars')} stars): a common pathogenic or "
                   "low-penetrance allele? Do not report as benign without review.")
    pm2 = _met(v, "PM2")
    if pm2 and "more frequent in one group" in (pm2[0].get("rationale") or ""):
        out.append(f"PM2 is based on the overall gnomAD frequency, but the variant is more frequent in one group "
                   f"(grpmax AF {v.get('grpmax_af'):.4g}, {v.get('grpmax_group')}): check the allele count in the "
                   "gnomAD browser before applying PM2.")
    not_ev = [c["code"] for c in v.get("criteria", []) if c["status"] == "not_evaluated" and c["code"] in COMPUTABLE]
    if not_ev and relevant:
        out.append(f"Not evaluated: {', '.join(dict.fromkeys(not_ev))} (data missing): review manually.")

    # ---- in silico
    heur = [c["code"] for c in _met(v, "PP3", "BP4") if c.get("source") == "heuristic"]
    if heur:
        out.append(f"{heur[0]} comes from an uncalibrated heuristic (no REVEL/SpliceAI score): confirm with "
                   "calibrated predictors.")

    # ---- database (ClinVar) classification
    basis = v.get("classification_basis") or ""
    if not basis.startswith("ACMG") and v.get("acmg_classification") and v["acmg_classification"] != cls:
        out.append(f"Reported class ({cls}) is taken from {basis.split(' (')[0] or 'a database record'}; the "
                   f"automated ACMG criteria give {v['acmg_classification']}. Review the record's evidence.")
    if "matched on the protein change" in basis:
        out.append("The database record matches the protein change only; the nucleotide change is not confirmed.")
    if not basis.startswith("ACMG") and (v.get("clinvar_stars") or 0) < 2 and basis.startswith("ClinVar"):
        out.append("The ClinVar record used has limited review (fewer than 2 stars).")
    if any("conflicting" in n.lower() for n in v.get("notes", [])):
        out.append("ClinVar submissions are conflicting: review them before reporting.")

    # ---- evidence entered by people
    for src, what in (("clinical", "Clinical evidence entered by the user"), ("user", "Criteria set by the reviewer"),
                      ("family", "Family evidence")):
        codes = [c["label"] for c in v.get("criteria", []) if c.get("source") == src and c["status"] == "met"]
        if codes and src != "family":
            out.append(f"{what} ({', '.join(codes)}): confirm the evidence and its source.")

    # ---- zygosity
    z = v.get("zygosity") or ""
    if z.startswith("homozygous") and relevant:
        sex = str((patient or {}).get("sex") or "").lower()
        xl = "XL" in str(ctx.get("inheritance") or "") or str(ctx.get("chromosome") or "") == "X"
        if not (sex.startswith("m") and xl):
            out.append("Apparently homozygous: exclude a deletion of the other allele or allele drop-out "
                       "(parental testing or a second assay).")

    # ---- change since the last analysis
    rc = v.get("reclassification") or {}
    if rc.get("class_changed"):
        out.append(f"Reclassified since the analysis of {rc['previous_date'][:10]}: {rc['previous_class']} -> {cls}"
                   + (f" (criteria added: {', '.join(rc['added'])}" if rc.get("added") else "")
                   + (f"{'; ' if rc.get('added') else ' ('}removed: {', '.join(rc['removed'])}" if rc.get("removed") else "")
                   + (")" if rc.get("added") or rc.get("removed") else "") + ".")
    return list(dict.fromkeys(out))


def sample_flags(sample):
    """Sample-level expert checks: QC warnings, missing gene-disease association, and a count of variant flags."""
    out = []
    c = sample.get("clinical") or {}
    for w in (sample.get("qc") or {}).get("warnings", []):
        out.append(f"QC: {w}")
    if sample.get("variants") and not c.get("diseases"):
        out.append("No gene-disease association annotated for this gene: check gene-disease validity "
                   "(e.g. ClinGen) before reporting.")
    ctx = sample.get("context") or {}
    gen = [n for n in ("ba1", "bs1", "pm2") if (ctx.get("thresholds") or {}).get(n) is None]
    if sample.get("variants") and gen:
        from .acmg import _threshold
        out.append("Generic frequency threshold used (" + ", ".join(f"{n.upper()} {_threshold(ctx, n):g}" for n in gen)
                   + "); a gene-specific threshold was not available.")
    for v in sample.get("variants", []):
        name = (v.get("hgvs_c_short") or v.get("hgvs_c") or v.get("hgvs_p") or v.get("id") or "")
        for f in v.get("review_flags") or []:
            out.append(f"{name}: {f}")
    return out


def apply(samples, patient=None):
    """Add review_flags to every variant and to each sample's clinical summary (call after genotype/family)."""
    for s in samples:
        for v in s.get("variants", []):
            v["review_flags"] = variant_flags(v, s.get("context") or {}, patient)
        s.setdefault("clinical", {})["review_flags"] = sample_flags(s)
    return samples

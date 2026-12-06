# Changelog

## CLAVAGEN 1.0.4 (2026-12-04) - reliable PM2 (gnomAD absence check), clearer evidence status and change-impact reports
Changes requested in expert feedback on the 1.0.3 manuscript and found in a real-genome check (Genome in a Bottle).
- **gnomAD absence check before PM2.** A variant that Ensembl VEP does not link to a gnomAD frequency is no longer treated as absent straight away. CLAVAGEN takes its genomic position from VEP and the surrounding reference sequence from Ensembl, lists every gnomAD v4 variant in a window around it, and compares them by the sequence each produces, which matches insertions and deletions however they are written (equivalent to left-aligning and trimming both). The normalised form is recorded (e.g. `7-1011-AT-A`). A match supplies the overall, per-group and FAF95 frequencies, so BA1/BS1/PM2 are assessed on real data. In the Genome in a Bottle check, 21 common UTR insertions/deletions had been called "absent" (PM2, VUS) because of this.
- **Coverage.** If the variant is still not found, gnomAD sequencing coverage at the position decides how reliable the absence is: adequately covered (at least 50% of exome or genome samples at 20x or more) -> PM2 applied at Supporting; limited coverage -> **PM2 "Needs review", not applied automatically** (confirm in the gnomAD browser and apply manually if justified); coverage not available -> PM2 applied with the warning "PM2 assessment may be affected by variant representation or population database coverage. Review the normalised variant and database evidence before clinical use." The decision depends on how reliable the lookup is, not on whether the variant is coding.
- **gnomAD quality filters.** A gnomAD call that failed gnomAD's own quality filters (e.g. AS_VQSR, AC0, InbreedingCoeff, typical in homopolymers and repeats) is not used: if only one dataset (exomes or genomes) failed, the other is used; if every call failed, the frequency is ignored and PM2 is set to **Needs review** - except when the only failure is AC0 (gnomAD lists the site but no high-quality genotype carries the allele): that is treated as not detected, and coverage decides PM2 as for any absence. FAF95 from a dataset that failed the filters is not used for BA1/BS1. (Found in the 1.0.4 benchmark: MYO6 c.2751dup, an expert-classified likely pathogenic frameshift, received BS1 from a 0.39% gnomAD frequency.)
- **Reliable gnomAD requests.** If the gnomAD API refuses a combined request for several regions (HTTP 400), CLAVAGEN asks again region by region, so one refusal no longer leaves a whole batch of variants unverified; gnomAD rate limits (HTTP 429) get up to five attempts with longer pauses; the reason for any remaining failure is recorded.
- **Audit trail.** Every variant records the database (gnomAD v4, gnomad_r4, GRCh38), the query, the normalised variant, the result and the coverage, shown in the report (new "Population check" line) and in the new `population_check` column.
- **Evidence status labels.** Criteria are shown as **Applied**, **Not applied**, **Not evaluated** (information missing or rule not applicable) or **Needs review** (an automated result exists but a known limitation means a person must decide). Needs review is shown in red and never counts towards the classification.
- **Conflicting evidence label.** The 2015 ACMG/AMP logic is unchanged: VUS only when the pathogenic and benign criteria each meet a classification rule; one opposing criterion does not override; BA1 stays stand-alone. Such variants are now labelled, e.g. "Conflicting evidence: Likely pathogenic and Likely benign criteria both met. Final classification: VUS (2015 ACMG/AMP rules). Bayesian points: 4 (points class: VUS)." Wherever the Bayesian points class differs from the final class, the report states that it is a separate result shown for information and does not replace the ACMG/AMP classification.
- **Generic-threshold warning.** When no gene-specific BA1/BS1/PM2 threshold is available, the criterion text and the patient's expert-check box say "Generic frequency threshold used; a gene-specific threshold was not available."
- **Change-impact report:** `clavagen compare-runs OLD.tsv NEW.tsv -o folder` compares two benchmark (or Genome in a Bottle) result files: agreement and per-class sensitivity/specificity before and after, every variant whose PM2 status or class changed (direction, variant type, indel or SNV, and whether it now agrees with the panel), the gnomAD check results, and examples.
- Benchmark: new columns `pm2_status`, `population_check`, `gnomad_coverage`.
- `clavagen check-connection` also checks the reference-sequence service, gnomAD region matching and gnomAD coverage.
- New `scripts/`: `giab_check.py` (real-genome check against Genome in a Bottle), `bias_conditions_run.py` and `bias_shared_caids.txt` (comparison on the BIAS-2015 benchmark variants with leave-one-out off).
- 119 tests.

## CLAVAGEN 1.0.3 (2026-11-28) - population-specific gnomAD data, MANE transcripts, expert-check flags and reclassification tracking
Answers to questions from a clinical geneticist on population data, transcript choice and reclassification.
- **gnomAD per genetic ancestry group.** The frequencies of every gnomAD v4 group (exomes and genomes) are now read from Ensembl VEP. Following ClinGen SVI, **BA1 and BS1 use the filtering allele frequency (FAF95) of the group with the highest value (grpmax)**, retrieved from the gnomAD API for single-nucleotide variants above the BS1 threshold; where FAF95 is not available (indels, API unreachable) the grpmax allele frequency is used and flagged for review. **PM2 stays on the overall allele frequency**, because a raw grpmax frequency is unstable at low allele counts (in the benchmark, PM2 on grpmax removed PM2 from 525 variants the panels gave it); when a variant is more frequent in one group, PM2 is flagged in red for a check of the allele count. grpmax excludes the bottlenecked groups (Amish, Ashkenazi Jewish, Finnish, Middle Eastern, remaining), as gnomAD does. The report shows the overall, grpmax and FAF95 values with their group. Without per-group data the overall frequency is used, as before.
- **MANE transcripts.** The gene's MANE Select and MANE Plus Clinical transcripts are looked up (Ensembl) and the analysed transcript is labelled; with only a gene symbol, MANE Select is used. A non-MANE transcript is flagged for review.
- **Expert check in red.** Points a specialist should verify are collected for every variant and sample and shown in red in the report (a box at the top of each patient section and in each variant card), the clinical summary, the cohort summary, the window and the new `expert_check` column: non-MANE transcript, failed or incomplete population data, criteria that could not be evaluated, heuristic in-silico evidence, a ClinVar class that differs from the automated criteria (or has fewer than 2 stars, conflicting submissions, a protein-only match), evidence entered by hand, apparent homozygotes, QC warnings, genes without a disease association, and reclassified variants.
- **Reclassification tracking.** Every analysis adds its variants to `variant_history.jsonl` in the results folder. A later analysis of the same variant (same transcript, any version) reports "first analysis", "unchanged since", "criteria changed" or, in red, "CHANGED: VUS -> LP (since date)" with the criteria added and removed (new `change_since_last_analysis` column).
- **Re-analysis with today's data:** `clavagen reanalyse <run folder>` or **Re-analyse** in History repeats a saved run, without the 30-day cache, and lists reclassified variants. Runs now keep a copy of their inputs and settings for this.
- **ClinGen BA1 exception list built in** (Ghosh et al. 2018: ACAD9, GJB2, HFE x2, MEFV x2, PIBF1, ACADS, BTD): these common variants never receive BA1. Previously the list had to be supplied in an annotation file. Because BA1 now uses the highest population frequency, a red flag also appears whenever BA1/BS1 contradicts a reviewed (2+ star) pathogenic ClinVar record.
- The first-start setup also installs matplotlib, so benchmark figures are drawn; `clavagen benchmark` warns at the start if it is missing.
- `clavagen check-connection` also checks that per-population frequencies, FAF95 and MANE data are returned.
- Benchmark: new columns `grpmax_af`, `faf95`, `transcript_mane`, `expert_check_flags`; coverage of these in the methods text.
- 105 tests.

## CLAVAGEN 1.0.2 (2026-11-27) - benchmark fixes, clinical evidence input and gene rule profiles
### New: guided clinical evidence and gene rule profiles
The full benchmark showed that most disagreements with ClinGen expert panels come from evidence a sequence cannot give (missing evidence) and from gene-specific panel rules (criterion assignment, evidence strength).
- **Guided clinical evidence** (window: patient form; command line: `--clinical-evidence`; patient table: `clinical_evidence` column). Users describe what they observed - informative meioses, cases in trans, homozygous probands, a functional assay with its OddsPath, de novo occurrences, case-control data, affected probands, healthy carriers, phenotype specificity, lack of segregation, alternative cause - and CLAVAGEN converts it to PP1, PM3, PS3/BS3, PS2/PM6, PS4, BS2, BS4, BP2, BP5 and PP4 with the published ClinGen rules (SVI PM3 and de novo points, Brnich 2019 OddsPath, Jarvik & Browning / Kelly segregation). The calculation is shown in the report.
- **Gene rule profiles** (window: section 3; command line: `--rules`): thresholds, criteria not used for the gene, fixed strengths, strength caps, start-loss PVS1 strength and segregation thresholds, copied from an expert panel specification. Every change is labelled with the profile's source.
- `clavagen evidence-template` writes an example of both files.
- **`clavagen simulate`**: a test cohort with random planted variants of 13 kinds (SNVs of every consequence, deletions, insertions, duplications, delins, exon-boundary, start/stop-loss, UTR) on RefSeq transcripts, with a patient table for the app and an answer key; `--run` analyses and scores it, `clavagen simulate-score` scores an analysis made in the app (variants found, exact HGVS, zygosity, extra calls, classification by kind).
- Benchmark: a "with clinical evidence" simulation adds the experts' clinical criteria to CLAVAGEN's automated ones. On the full Evidence Repository (run 2), 3-tier agreement rises from 63.4% to 81.5% and Cohen's kappa from 0.44 to 0.70.
- `clavagen benchmark-figures` now also recounts the summary, tables, methods text and report.

### Fixes from the first benchmark pilot
Found in the first benchmark pilot (PAH, MYH7, BRCA1, 48 variants).
- **Fixed: no REVEL scores.** Ensembl VEP attaches REVEL only to Ensembl transcripts, so the lookup on the RefSeq transcript never returned one. PP3/BP4 for missense variants then fell back to the uncalibrated heuristic, which missed PP3 for many pathogenic missense variants and gave BP4 to others. Single-nucleotide changes are now looked up a second time by genomic position, and the REVEL score of the matching MANE Select transcript is used (calibrated PP3/BP4, Pejaver et al. 2022).
- **Fixed: older transcript versions got no population or in-silico data.** VEP only resolves current RefSeq versions, so an HGVS on e.g. `NM_000257.3` or `NM_000277.2` returned nothing: common benign variants missed BA1/BS1 and rare variants missed PM2. When the coding sequence has the same length in the current version (so c. numbering is unchanged), variants are now looked up on the current version. Exceptions, which keep the old version:
  - positions where the reference base changed between versions (e.g. 2 positions in PAH `NM_000277.1`);
  - intronic variants when exon boundaries cannot be compared (old records often have no exon annotation);
  - UTR variants (c.-/c.*), whose numbering can shift.

  A note in the report says which version was used.
- A single HGVS that VEP cannot read no longer drops the data of the other variants in the same request.
- A variant VEP cannot resolve is no longer treated as "absent from gnomAD" (which would wrongly give PM2).
- **Fixed (found in the full 11,702-variant benchmark):**
  - **PVS1 missing for variants on non-MANE transcripts.** Only ClinVar records on the exact transcript were counted to decide whether loss of function is a disease mechanism, so null variants described on another transcript (e.g. HNF1A `NM_001306179.2`, GCK `NM_001354803.2`) got no PVS1. The truncating-variant count is now gene-level (any transcript); in leave-one-out benchmarking it is reduced by one.
  - **BP4 on null variants.** A low SpliceAI score gave BP4 to 1,136 nonsense/frameshift variants (and to start/stop-loss, in-frame and UTR variants). SpliceAI-only BP4 now applies only to synonymous and non-canonical intronic variants (ClinGen SVI splicing recommendations).
  - **Contradictory BP4 + PP3 on missense variants.** REVEL-based BP4 now needs SpliceAI <= 0.1; with SpliceAI >= 0.2 the variant gets PP3 (splicing) instead.
  - **PP3 combined with PVS1** (130 variants): no longer counted twice for the same null effect.
  - **BP3 too permissive:** a nucleotide repeat (e.g. TTT = Phe-Phe) counted as a "repetitive region". BP3 now needs a protein-level repeat (>=5 identical residues, or a di-/tri-peptide motif x3); otherwise PM4.
  - **VEP version lag:** NCBI can be a version ahead of Ensembl VEP (e.g. NM_000249.5 vs .4); a failed lookup is retried on the other version.
  - **UTR variants on older transcript versions** are now looked up on the current version when the UTR sequence next to the CDS is unchanged up to that position.
  - **A failed lookup for one variant no longer counts as "absent from gnomAD"** when other variants in the same analysis were found.
  - A heuristic BP4 is no longer added against a splicing PP3 (2 variants in run 2).
  - Benchmark: variants whose expert HGVS cannot be placed on the RefSeq transcript record (promoter positions beyond its 5' end, a different reference base) are counted as "not testable", not as errors.
  - **Benchmark:** a dropped internet connection marks the variant as an error (tried again by `--resume`) instead of classifying it without gnomAD data; indels written at a non-3' position (e.g. `c.904delT` for `c.907del`) are matched by their sequence; new `vep_resolved` column; the transcript version actually used is recorded per variant.
- **Fixed:** `c.470_471delGAinsAC` and `c.470_471delinsAC` are now recognised as the same variant (one pilot variant was reported as "not recovered").
- **Fixed:** the `clavagen example` command (worked HBB demo) stopped with an error since 1.0.0.
- **Benchmark outputs for publication:**
  - statistics with 95% confidence intervals (Wilson score) for every agreement measure, Cohen's kappa (3-tier) and linearly weighted kappa (5-class) with bootstrap intervals, P/LP and B/LB sensitivity and PPV, direction of disagreements, evidence coverage (gnomAD, REVEL), and breakdowns by expert panel, gene, variant type and expert tier (checked against statsmodels and scikit-learn);
  - manuscript tables (`tables/*.csv`), a methods-and-results draft with the numbers filled in (`methods_and_results.md`), and draft figure legends;
  - six figures in `figures/`, as 600 dpi PNG plus vector PDF and SVG, sized for journal columns with a colour-blind-safe palette (needs matplotlib; redraw any time with `clavagen benchmark-figures <folder>`);
  - full per-variant records (`benchmark_results.jsonl`) and more TSV columns (protein change, variant type, criteria with strengths, REVEL, SpliceAI, transcript used, ClinVar and Allele Registry IDs, disease, inheritance, time per variant);
  - run metadata for reproducibility: SHA-256 of the Evidence Repository file, its row filtering, Ensembl release, software and Python versions, command, start and end time;
  - `--resume` continues an interrupted run without re-analysing finished variants; progress lines show the estimated time left.
- Benchmark: new `population_af` column, and data-source notes (transcript version, VEP problems) in the `note` column.
- 91 automated tests.

## CLAVAGEN 1.0.1 (2026-11-23) - benchmark improvements
- **Fixed: indirect information leakage in the benchmark.** The leave-one-out step removed the tested variant's own ClinVar record, but hotspots and the loss-of-function mechanism are derived from ClinVar before that step:
  - a residue is a hotspot with ≥2 distinct P/LP missense variants;
  - a gene is treated as loss-of-function with ≥3 P/LP truncating variants.

  The tested variant could therefore count towards its own PM1 or PVS1 evidence. Both are now recounted without it. Values from the built-in gene list, the user's annotation file or gnomAD constraint (LOEUF) are kept. The benchmark report says which hotspots or LOF calls were removed.
- **Fixed: protein-only records of the tested variant.** A ClinVar record that gives only the protein change was not removed by the DNA-based exclusion, and could match the variant as "same amino-acid change" (PS1 from its own record). The benchmark now also excludes records with the same protein change and no DNA description.
- **Checked end to end:** tests run the full analysis with and without leave-one-out, and fail if either leak returns. No other criterion uses ClinVar counts: PP2 comes from gnomAD constraint and BP1 from the annotation.
- **New: why classifications differ.** Each disagreement with the expert panel is given one main cause:
  - *missing evidence:* the experts used data a sequence-based tool cannot have;
  - *criterion assignment:* a computable criterion applied by only one side;
  - *evidence strength:* same criterion, different strength.

  The expert classification is also recalculated from computable criteria only (PVS1, PS1, PM1, PM2, PM4, PM5, PP2, PP3, BA1, BS1, BP1, BP3, BP4, BP7). Agreement with it measures genuine tool errors. New columns in `benchmark_results.tsv` and a new section in the report.
- Evidence strengths from the Evidence Repository (e.g. `PM2_Supporting`, `PVS1_Strong`) are now kept, not reduced to the base code.
- Remaining indirect sources, noted as limitations: prediction tools trained on known disease variants (e.g. REVEL), and ClinVar entries added after the expert curation.
- **Fixed: CLAVAGEN opening in Chrome instead of its own window.** On first start the launcher installed the window component (pywebview) in the same step as the optional Biopython, so a Biopython failure (e.g. on a very new Python) also blocked the window component. The launcher also never tried again. Now:
  - the window component is installed on its own;
  - if it is missing, the launcher retries automatically, at most once a day, so starts stay fast without internet;
  - this applies to macOS, Windows and Linux.
- macOS start files call the shared launcher through `bash`, so they work even if the executable permission was lost (e.g. after uploading files through the GitHub website).
- 50 automated tests.

## CLAVAGEN 1.0.0 (2026-11-21) - first public release
The project is renamed **CLAVAGEN** (CLassification, Alignment, VAriant calling, GENotype & GENealogy).
It was formerly **ACMG-VarCall**; this release is functionally ACMG-VarCall V12.

- **New name everywhere:**
  - package `clavagen` and command `python3 -m clavagen ...`;
  - app `CLAVAGEN.app`, window title and report headers;
  - default results folder `Documents/CLAVAGEN Results`.
- **Old name still works:** `python3 -m acmg_varcall ...` and `import acmg_varcall` forward to CLAVAGEN.
- **Settings carried over:** on first start, `~/.acmg_varcall` (settings, reference library, database cache) is copied to `~/.clavagen`. Your saved results folder and history are kept.
- **GitHub files:** LICENSE, `.gitignore`, `CITATION.cff` and a GitHub README with screenshots.
- **Demo results** in `examples/` regenerated with this release.
- **CELF2 family** added as a worked example (`examples/CELF2_family/`: mixed file types, compound heterozygous proband, de novo frameshift).
- **Fixes:**
  - **Gene symbol offline:** it is now read from the reference header (`gene=CELF2`, `(CELF2)`, `GN=CELF2`) on the command line too, not only in the window. Without it the genotype step was skipped.
  - **Genotype without a gene symbol:** variants are now grouped per reference sequence instead.
  - **`--ref-setting` by gene symbol:** it accepts a gene symbol as well as a reference ID (e.g. `CELF2:inheritance=AR`).
  - **Indels in a consensus/text sequence:** these are reported with *unresolved* zygosity instead of homozygous, because such a sequence cannot show a heterozygous indel.
  - **Cohort overview:** variants found in several files of one patient are listed once.
  - **Pedigree:** the proband arrow no longer overlaps the name.

The versions below were released as `ACMG-VarCall_V<n>`.

## V12 (2026-11-21)
- **Genotype per patient, not per file.** All of a patient's variants in a gene are combined across their files (amplicons, forward/reverse traces, consensus). Before, a compound heterozygote whose two variants were in different files was never recognised, because each file was interpreted alone.
- **Compound heterozygosity reported whatever the classification.** Two heterozygous variants are described as:
  - *compound heterozygous, in trans* (phase from the family analysis);
  - *in cis*;
  - *phase unknown (possible compound heterozygote)*, with a recommendation to establish phase.
  Before, this was only mentioned when both variants were P/LP. The class of each allele is stated next to it (both P/LP, one P/LP + one VUS, or both VUS), with the matching clinical wording.
- **Variant (mutation) types in the genotype:**
  - each allele is labelled null (nonsense, frameshift, canonical splice, start-loss), missense, in-frame, stop-loss, splice region or synonymous;
  - the genotype states the combination (e.g. *null (nonsense) / missense*);
  - comments cover null/null, null/missense and missense/missense genotypes;
  - a note explains when a null allele could not get PVS1 because loss of function is not established for the gene.
- **New "Genotype" box** in the report (and line in the Markdown summary). The cohort overview status now leads with the genotype, e.g. "Compound heterozygous, in trans (confirmed by testing both parents) - both variants VUS [null (nonsense) / missense]".
- Single heterozygous VUS are shown as "Heterozygous VUS [type]" instead of "No reportable finding".
- Protein input: two variants on separate input sequences are flagged as a possible compound heterozygote (confirm at DNA level).
- Version 12.0.0.

## V11 (2026-11-21)
- **Fixed: frameshifts in protein queries were missed.** A frameshifted protein matches the reference only up to the break, so the local alignment stopped there and the report said "No variants detected" (a false negative). Protein queries are now checked for what the alignment left out:
  - **Frameshift:** the query continues with new residues (and usually stops early), e.g. `p.(Phe42LeufsTer19)`. Residues that aligned by chance just after the break are absorbed into the frameshift rather than called as separate missense variants. Without a stop in the supplied sequence the name ends in `fsTer?`.
  - **Premature stop:** a query ending in `*` before the reference end is called as nonsense, e.g. `p.(Gln40Ter)`.
  - **Stop-loss:** residues beyond the reference stop are called as an extension, e.g. `p.(Ter148GlyextTer?)`.
  - **Partial sequence:** a query that simply ends early gets a QC warning naming the residues not analysed (end a complete protein with `*`).
- **DNA change inferred for protein frameshifts:** every 1, 2, 4 or 5 nt deletion and 1 or 2 nt insertion near the break is tested against the transcript (DNA reference or RefSeq). A unique explanation is reported (e.g. `c.126_129del`, 3'-normalised) and used for database lookups; when codon redundancy allows several (e.g. `c.50dup` or `c.50_51insA`), all are listed.
- Nucleotide inference for protein queries now also works offline when the reference is a DNA sequence.
- Exon junctions from the annotation or RefSeq are used for PVS1/NMD prediction with protein references.
- **Fixed: de novo variants in siblings were not reported.** De novo checks ran only on the proband's variants. A variant in a sibling that is absent in both parents is now reported as de novo; PM6 (or PS2 with confirmed parentage) is applied when that sibling is affected.
- **Fixed: heterozygous indels in reverse Sanger reads.** When a reverse read is turned round, the out-of-register double peaks lie before the indel rather than after it. They were called as dozens of false heterozygous SNVs; the alleles are now separated correctly and one heterozygous indel is called (forward and reverse reads agree).
- Version 11.0.0.

## V10 (2026-11-20)
- **Fixed:** importing a second patient list (e.g. the HBB family after the SOD1 family) added no patients. Patients whose IDs were already in the list (`P1_Father`, `P2_Mother`...) were skipped silently, so it looked like a 7-patient limit. There is no patient limit.
- **New dialog for duplicate IDs on import:**
  - **Rename new patients** (the Family ID is added in front, e.g. `FAM-HBB-01_P1_Father`; recommended);
  - **Replace existing**;
  - **Skip duplicates**;
  - **Cancel**.
  - The message after import lists exactly what was renamed, replaced or skipped.
- **Clashing Family IDs** from a different list are detected and renamed (e.g. `FAM-HBB-01_2`) unless you confirm they are the same family, so separate families are not merged.
- **Several patient lists** can be selected in one import.
- Version 10.0.0.

## V9 (2026-11-20)
- **Several references in one run:** section 1 is now a reference list.
  - Add references from multiple FASTA files, RefSeq accessions or pasted text.
  - The gene is detected per reference.
  - Settings per reference: gene, inheritance (AD, AR, AD/AR, XLR, XLD) and CDS range. No annotation file is needed.
  - Preview works for each reference or for all of them.
  - A duplicate reference ID is reported.
- **Reference library:** save references and their settings for future sessions, and add them back with one click.
- **Patient → gene:** optional "Reference / gene" choice in the pop-up and a `reference` CSV column; auto-matching stays the default.
- **Cohort overview** shows the gene for every variant.
- **Command line:** new `--ref-setting REF_ID:key=value` option for `run` and `cohort` (several `-r` allowed).
- **Per-reference settings** match with or without the version number (NM_000454 = NM_000454.5).
- **"Load multi-gene example":** HBB + SOD1, two families, 12 people.
- **Tests:** 33 automated tests.
- Version 9.0.0.

## V8 (2026-11-20)
- **Family and couple analysis:** Family ID, relationship and affected status per patient (pop-up, CSV).
  - De novo evidence (PS2/PM6).
  - Phase in the proband (PM3 in trans / BP2 in cis), with compound-heterozygote detection.
  - Segregation (PP1 / BS4).
  - Reduced-penetrance notes.
  - Couple reproductive risk (proband + partner, mother + father).
  - Members are re-classified with the family evidence.
  - Outputs: pedigree drawing, segregation table, family section in reports, "Load family example".
- **Sanger trace (.ab1) input:**
  - ABIF reader, verified against Biopython on real files;
  - quality trimming;
  - heterozygous SNV calling from double peaks;
  - heterozygous indel detection by allele separation;
  - automatic handling of reverse reads;
  - per-variant chromatograms;
  - upload in the Add-patient pop-up.
- **All DNA queries:** reverse-orientation sequences are detected and reverse-complemented automatically.
- **Benchmark tool** (`benchmark` command) against ClinGen Evidence Repository expert-panel classifications: leave-one-out, ClinVar override off, agreement/critical discordance/confusion matrix/per-criterion precision-recall.
- **First-run setup** now also installs Biopython for faster alignment.
- **Fixed:** exon number for cDNA references was always reported as exon 1.
- **Examples:** `examples/family/family_example.csv`, `examples/traces/` (simulated .ab1 files).
- **Tests:** 29 automated tests (family, traces, benchmark added).
- Version 8.0.0.

## V7 (2026-11-19)
- **Known variants are now classified from ClinVar at any review level** by default (previously ≥2★ only).
  - For example, SOD1 p.Cys7Ser (ClinVar Pathogenic, 1★) is now reported as Pathogenic instead of VUS.
  - 0-1★ records are labelled "limited review". The automated ACMG class and criteria are always shown next to them.
- **New setting "Classify known variants from ClinVar"** (any / ≥1★ / ≥2★ / ≥3★ / off); `--clinvar-min-stars`, `--no-clinvar-class` on the command line (`run` and `cohort`).
- **Your own known-variant list** is also used as a classification source and takes priority over ClinVar for the same variant.
- **Conflicting ClinVar classifications** are not used; the automated class is reported with a note to review the submissions.
- **Protein changes that two nucleotide changes could explain** (e.g. Cys7Ser: c.19T>A or c.20G>C) are matched to ClinVar through all candidates.
- **SOD1 example:** Patient 4 (p.Cys7Ser) added; new regression tests.
- Version 7.0.0.

## V6 (2026-11-19)
- **Fixed:** known ClinVar pathogenic variants given as protein sequences (e.g. SOD1 p.Lys4Glu, p.Ala5Ser) were reported as VUS.
  - **ClinVar review stars** are now read. A reviewed record (≥2★, no conflicts) gives the **reported class**. The automated ACMG class, criteria and basis are always shown next to it. This can be switched off in the window or with `--no-clinvar-class`.
  - **Protein input:** the nucleotide change is inferred from the RefSeq codon (e.g. p.Lys4Glu → c.10A>G). It is used for gnomAD (PM2), REVEL (PP3) and exact ClinVar matching.
  - **PS1 for protein input** applies when the same amino-acid change is an established pathogenic variant. PM5 is no longer combined with PS1.
- **Fixed:** online search "not available":
  - **NP_ protein accessions** in the reference header (e.g. `NP_000445.1`) are resolved to the gene and transcript via NCBI.
  - **SSL certificates** now work with python.org macOS builds (certifi, or the system bundle). The start files install `certifi`, including into environments set up by earlier versions.
  - **Clear error messages** explain SSL, firewall/proxy, no internet and timeouts.
  - **New "Check connection" button** and `check-connection` command.
- **Fixed:** the review status "...no conflicts" was misread as conflicting.
- **Inheritance from UniProt** now records both modes when a disease is AD and AR.
- **SOD1** added to the built-in knowledge (ALS1, STAHP).
- **Clearer variant sentences** for protein input, which previously read "Not missense...".
- **Report layout fix:** the criteria table no longer stretches.
- **SOD1 protein example** added (`examples/SOD1_protein/`); regression tests now cover this case.
- Version 6.0.0.

## V5 (2026-11-19)
- **Multiple patients in one analysis:**
  - "+ Add patient" opens a pop-up window for ID, sex, age, indication, phenotypes, reviewer evidence, the patient's own sequence(s) and notes;
  - "Save & add another" stays open for the next patient;
  - each patient can be edited, copied or removed;
  - duplicate IDs and missing sequences are rejected.
- **Import a patient list** from CSV/TSV/JSON (`examples/patients_example.csv`).
- **Results:**
  - new patient selector;
  - new "Cohort overview" tab showing every patient and variant.
- **Run folder layout:**
  - one sub-folder per patient;
  - `cohort_summary.html` / `.tsv`, `run_summary.json`, `shared_inputs/`.
- **One patient's failed analysis no longer stops the others;** the reason is reported.
- **Faster online lookups:** they are shared across patients in a run.
- **History** lists all patients of each run. Single-patient runs from V3/V4 still open.
- **Command line:** new `cohort` command (`--patients table.csv`).
- **Example:** the HBB example now loads 5 patients, each with their own clinical details.
- Version 5.0.0.

## V4 (2026-11-19)
- **Choose where results are saved:**
  - "Choose folder..." opens a native folder dialog (Finder on macOS, folder browser on Windows); you can also type a path.
  - The choice is remembered.
  - The default is `Documents/ACMG-VarCall Results`.
- **Automatic annotation (default on), built from public databases:**
  - ClinVar: known P/LP variants, hotspots, LOF mechanism;
  - NCBI RefSeq: transcript sequence, CDS and exons;
  - UniProt: domains, functional sites, diseases and inheritance;
  - gnomAD: constraint;
  - Ensembl VEP, for each detected variant: gnomAD allele frequency, REVEL, SpliceAI, AlphaMissense and rsID.
  - It degrades gracefully when offline.
- **References can be given as a RefSeq accession** (e.g. `NM_000518.5`); the sequence is downloaded.
- **Known pathogenic variants:** the automatic ClinVar search plus a manual list or file (window box, `-k` on the command line).
- **New "Preview online annotation" button.**
- **"Annotation sources" section** in every report, recording what was retrieved and when.
- **Responses are cached for 30 days** in `~/.acmg_varcall/cache`, for reproducibility.
- **PM1** now also uses UniProt active/binding sites and ClinVar-derived hotspots.
- **Command line:** new `--offline` and `-k/--known` options.
- Version 4.0.0.

## V3 (2026-11-19)
- **Opens as its own application window instead of a Safari or browser tab:**
  - a native window via pywebview (installed automatically on first start);
  - otherwise an Edge/Chrome app-mode window;
  - the browser is used only as a last resort.
- **macOS app** (`ACMG-VarCall.app`, with an icon) that starts without a Terminal window.
- **Windows:** the start file runs without leaving a console window open. New `Create_Desktop_Shortcut_Windows.bat` adds a Desktop icon.
- **New Results screen showing all outputs inside the window:**
  - variant maps, full report, alignments, clinical summary and file list;
  - buttons to open the results folder and to print or save a PDF.
- **History screen** to re-open previous analyses.
- **PNG images** of every variant map are now saved next to the SVG files. The command line also does this when `cairosvg` or `rsvg-convert` is available.
- New `app` command, with `--window native|app|browser`.
- Version 3.0.0.

## V2 (2026-11-19)
- **Double-click start files:** `Start_Windows.bat`, `Start_Mac.command`, `start_linux.sh`.
- **New browser-based window** (`acmg-varcall web`):
  - paste or load sequences, annotation and patient details;
  - "Load HBB example" button;
  - results table with links to the report, maps, alignments, summaries, TSV and VCF.
  - It uses only the Python standard library and runs on 127.0.0.1, so no data leaves the computer.
- **Each run is saved** to `results/<date_time>_<patientID>/`, together with a copy of its inputs.
- **`acmg-varcall gui`** (tkinter window) now falls back to the browser window if tkinter is missing.
- Version 2.0.0.

## V1 (2026-11-19)
- **Initial release:**
  - sequence input;
  - local alignment and variant calling;
  - HGVS nomenclature and consequence prediction;
  - ACMG/AMP + ClinGen SVI classification;
  - SVG variant maps;
  - HTML/Markdown/JSON clinical summaries, TSV and VCF;
  - CLI, wizard and tkinter GUI.

# CLAVAGEN

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24641213.svg)](https://doi.org/10.5281/zenodo.24641213)

**CL**assification · **A**lignment · **VA**riant calling · **GEN**otype & **GEN**ealogy

ACMG/AMP variant classification for patients and families, from DNA, protein or Sanger sequences.

![Python](https://img.shields.io/badge/python-3.8%2B-blue) ![Platforms](https://img.shields.io/badge/platform-macOS%20%7C%20Windows%20%7C%20Linux-lightgrey) ![License](https://img.shields.io/badge/license-MIT-green) ![Tests](https://img.shields.io/badge/tests-105%20passing-brightgreen)

CLAVAGEN is a desktop application for individual patients and whole families:
- **Input:** it reads DNA sequences, protein sequences and Sanger traces (`.ab1`) in common file formats, against one or several reference genes.
- **Variant calling:** it aligns each sequence to its reference and calls substitutions, insertions, deletions and frameshifts, with standard HGVS names and zygosity.
- **Annotation:** it annotates each variant automatically from ClinVar, gnomAD, Ensembl VEP and UniProt.
- **Classification:** it applies the ACMG/AMP guidelines with ClinGen refinements.
- **Genotype:** it builds each patient's genotype, including compound heterozygosity and variant types.
- **Family analysis:** it uses relatives' results to establish de novo status, phase, segregation and couples' reproductive risk.
- **Output:** it produces variant maps, local alignments, chromatograms, pedigrees and clinician-ready reports.

> **Decision-support tool.** All automated classifications must be reviewed by a qualified clinical scientist or medical geneticist before clinical use.

![Cohort overview](docs/images/04_cohort.png)

## Features

| Area | What CLAVAGEN does |
|---|---|
| **Input** | DNA (FASTA, multi-FASTA, `.seq`, `.txt`, raw text) with IUPAC codes for heterozygous sites; protein sequences; Sanger traces (`.ab1`, forward and reverse); several references (genes) in one run; RefSeq accessions downloaded automatically |
| **Alignment & calling** | Affine-gap local alignment (pure Python, optional Biopython); SNVs, MNVs, insertions, deletions, duplications; HGVS 3′ normalisation; c. and p. names; exon/intron and NMD prediction |
| **Sanger traces** | ABIF reader, quality trimming, heterozygous SNVs from double peaks, heterozygous indels separated into two alleles (forward and reverse reads), chromatogram per variant |
| **Protein input** | Missense, nonsense, frameshift (`p.(Phe42LeufsTer19)`), stop-loss; DNA change inferred from the transcript |
| **Annotation** | ClinVar (with review stars), RefSeq, UniProt, gnomAD v4 per genetic ancestry group (grpmax allele frequency and filtering allele frequency FAF95), Ensembl VEP (REVEL, SpliceAI, AlphaMissense); MANE Select / Plus Clinical labelling of the transcript; 30-day cache; offline mode |
| **Classification** | ACMG/AMP 2015 + ClinGen SVI (PVS1 decision tree, PM2_Supporting, calibrated REVEL), point-based tiers shown separately; ClinVar classification reported for known variants, automated class always shown beside it; each criterion labelled Applied / Not applied / Not evaluated / Needs review; conflicting evidence labelled |
| **PM2 absence check** | Before PM2, the variant is matched to gnomAD by sequence (insertions and deletions however written) and gnomAD coverage is checked; low coverage gives PM2 "Needs review"; the query and normalised variant are recorded |
| **Genotype** | One genotype per patient and gene across all files: heterozygous, homozygous, compound heterozygous (in trans / in cis / phase unknown), with variant types (null, missense, in-frame …) |
| **Clinical evidence** | Guided input of what you observed (informative meioses, cases in trans, functional assay OddsPath, de novo occurrences, case counts, healthy carriers, phenotype specificity), converted to criteria and strengths with the published ClinGen rules; the calculation is shown in the report |
| **Gene rule profiles** | Gene-specific settings copied from an expert panel specification (ClinGen CSpec): thresholds, criteria not used, fixed strengths and caps, start-loss PVS1, segregation thresholds |
| **Expert check** | Points to verify before reporting shown in red: non-MANE transcript, missing or uncertain population data, a ClinVar class that differs from the automated criteria, evidence entered by hand, apparent homozygotes, QC problems |
| **Reclassification** | Every classified variant is logged; a later analysis shows what changed since the last one (red when the class changed); `clavagen reanalyse` or *Re-analyse* in History repeats an old case with today's ClinVar and gnomAD data |
| **Families** | De novo (PS2/PM6, also in siblings), phase (PM3/BP2), segregation (PP1/BS4), couple reproductive risk, pedigree drawing |
| **Outputs** | Variant maps (SVG/PNG), local alignments, chromatograms, HTML report, clinical summary (Markdown/JSON), TSV, VCF, cohort overview |
| **Benchmark** | Compares the automated engine with ClinGen expert-panel classifications (Evidence Repository), with confidence intervals, kappa, breakdowns by panel and variant type, a simulation of entered clinical evidence, manuscript tables and 600 dpi figures; `compare-runs` change-impact report between two versions |

## Screenshots

| New analysis | Patient window (with Sanger traces) |
|---|---|
| ![New analysis](docs/images/01_new_analysis.png) | ![Patient window](docs/images/03_add_patient.png) |
| **Family analysis and pedigree** | **Report with genotype** |
| ![Family](docs/images/05_family.png) | ![Report](docs/images/06_report.png) |

## Quick start

The only requirement is **Python 3.8 or newer** ([python.org](https://www.python.org/downloads/); on Windows tick *"Add Python to PATH"*).

```bash
git clone https://github.com/Sattar-Sol/CLAVAGEN.git
cd CLAVAGEN
```

| System | Start |
|---|---|
| macOS | double-click `CLAVAGEN.app` (first time: right-click → Open) or `Start_Mac.command` |
| Windows | double-click `Start_Windows.bat` |
| Linux | `./start_linux.sh` |

The first start creates a private environment in the folder (about a minute, needs internet once). The app opens in its own window; everything runs locally on your computer.

### Command line

```bash
python3 -m clavagen run -q patient.fa -r NM_000518.5 -o results/                 # one patient
python3 -m clavagen run -q trace_F.ab1 -q trace_R.ab1 -r reference.fa -o results/ # Sanger traces
python3 -m clavagen cohort --patients patients.csv -r HBB.fa -r SOD1.fa \
        --ref-setting SOD1:inheritance=AD/AR -o results/                          # several patients / genes / families
python3 -m clavagen benchmark --erepo erepo.tsv -o bench/                         # ClinGen benchmark
```

## Examples

| Folder | Content |
|---|---|
| `examples/CELF2_family/` | 7-member family with mixed file types (`.ab1`, `.fasta`, `.seq`, `.txt`, multi-FASTA, protein): compound heterozygous proband, carriers, de novo frameshift |
| `examples/family/` | HBB family (recessive) |
| `examples/SOD1_protein/` | protein-level queries |
| `examples/protein_frameshift/` | frameshift and nonsense in protein sequences |
| `examples/traces/` | simulated Sanger traces |
| `examples/demo_results_cohort/` | example output |

## Documentation

- [User guide](docs/USER_GUIDE.md): every option of the window and the command line.
- [Software description (PDF)](docs/CLAVAGEN_Software_Description.pdf): what CLAVAGEN does, for clinical and genetic users.
- [Changelog](CHANGELOG.md): full history, including the earlier ACMG-VarCall versions.

## Tests

```bash
python3 -m pytest -q tests      # 105 tests, with or without Biopython
```

## Limitations

- **Scope:** it analyses targeted sequences (Sanger, amplicons, cDNA, proteins), not whole-exome or genome VCF pipelines.
- **Validation:** traces have been tested on real file formats with simulated variants. Validate on your laboratory's own data before use.
- **Clinical input:** some criteria need information a sequence cannot give (functional studies PS3/BS3, case data PS4, segregation PP1, phase PM3, phenotype PP4). Enter it with the guided clinical-evidence form or file; family evidence is applied automatically when relatives are sequenced.
- **Databases:** online annotation needs internet access to NCBI, Ensembl, UniProt and gnomAD.

## Citation

If you use CLAVAGEN, please cite it as described in [`CITATION.cff`](CITATION.cff).

## License

[MIT](LICENSE).

# Inter-site spacing and cooperative microRNA repression in hepatocellular carcinoma

Code, locked analysis plans, and results for:

> E. Brown. *Inter-Site Spacing and Cooperative MicroRNA Target Repression in Hepatocellular Carcinoma Transcriptomes.* Submitted to ICCABS 2027.

The study tests one prediction. If two miRNAs bound to the same 3′ UTR repress their target cooperatively when their seed sites are 13–35 nt apart, then the miRNA×miRNA interaction in tumor expression data should be stronger for such close-site pairs than for far-site pairs (>100 nt) on the same gene.

## Design

- **Per triplet** (gene, miRNA a, miRNA b): the HC3-robust t-statistic of the a×b interaction. The model is gene ~ cubic(a) + cubic(b) + a·b + covariates.
- **Difference-in-differences (DiD):** the real pair is compared with matched decoy pairs, on the target and on matched placebo genes.
- **D3:** the mean DiD over all triplets, which measures overall pair-specific interaction.
- **SPw_st:** close-minus-far DiD within each gene × site-count stratum, studentized. p-values come from 999 permutations of the miRNA data within sequencing plate (TCGA) or processing batch (GSE22058).

## Results

| Cohort | Test | z | one-sided p | Decision |
|---|---|---|---|---|
| TCGA-LIHC (367 tumors, 2,779 triplets) | D3 | −0.05 | 0.490 | not significant (Holm) |
| | SPw_st | −1.75 | 0.035 | not significant (Holm-adjusted p 0.070) |
| GSE22058 (96 tumors, 2,601 triplets) | SPw_st (pre-specified primary) | −1.87 | 0.028 | significant: independent support for the suggestive TCGA association |

These are statistical associations, not proof of molecular cooperation.

## Pre-specification

Each plan was locked with a SHA-256 hash before the corresponding outcome data were analyzed. The analysis scripts refuse to run if the plan's hash does not match its lock record.

| Plan | Locked | SHA-256 |
|---|---|---|
| `data/pilot_v32/PILOT_PLAN_v3.2_2026-11-22.md` (TCGA) | 2026-11-22 23:19:17 | `0e50deb72d2dfbc2d39b5aade9c0d9d79863a41cab9ee73d02cc80a5e5903977` |
| `data/gse22058_replication/ADDENDUM_R1_GSE22058_2026-11-23.md` (replication) | 2026-11-23 17:23:15 | `87b88458cdf6a4614218195a0b19490095c544ee99da1cf37cf2538fa8b2c97e` |

The reproducibility manifests (`data/pilot_v32/reproducibility_manifest.txt` and `data/gse22058_replication/reproducibility_manifest_R1.txt`) record:
- the SHA-256 of every script and input file
- the random seeds
- the software versions

The analysis scripts at the repository root are byte-identical to the versions in those manifests.

`data/AUDIT_ICCABS_2026-12-17.md` reports a retrospective audit:
- calibration figures recomputed from the raw simulation tables
- manifest hashes re-checked
- both analyses rerun from the data, with every per-triplet DiD reproduced exactly

## Repository layout

```
prep/                      data download and preparation (run once, in order below)
pilot_v2_engine.py ...     shared engine (loading, candidate set, placebos, model)
pilot_v3_engine.py         decoy pairs and DiD
pilot_v31_engine.py        spacing classes
pilot_v32_engine.py        site-count strata, SPw_st, Holm
pilot_interaction_v32.py   TCGA-LIHC analysis (locked plan v3.2)
gse22058_prepare.py        GSE22058 preparation (outcome-blind)
gse22058_engine.py         GSE22058 engine
replicate_gse22058.py      replication analysis (locked addendum R1)
lock_plan_v32.py, lock_addendum_gse22058.py   locking scripts
figures/make_figures.py    Figures 1-3 from the saved results
archive/                   earlier plan versions, kept for the record
data/
  pilot_v32/               locked TCGA plan, lock record, manifest
  pilot_v32_results/       TCGA results (log, per-triplet DiD, permutation null, sensitivity, candidates)
  pilot_v32_report/        TCGA results report and post hoc descriptives (labeled as such)
  pilot_v32_checks/        pre-lock checks: dependence, realistic power (sim9), multiplicity, plan-vs-code
  pilot_v31_audit/         audit of the earlier plan: simulations (sim8) that motivated SPw_st
  gse22058_replication/    locked addendum, manifest, results, simulations (sim10), checks
  qc_plate_audit/          TCGA sample metadata (plates, sites, QC flags)
```

## Data

Raw data are public and are not redistributed here.

- **TCGA-LIHC:** NCI Genomic Data Commons (https://portal.gdc.cancer.gov). The files are BCGSC miRNA isoform quantifications, summed to mature miRNAs, and STAR gene counts. `prep/feasibility_screen.py` then `prep/download_tcga_lihc.py` fetch them through the GDC API.
- **GSE22058:** Gene Expression Omnibus (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22058), platforms GPL10457 (miRNA qPCR) and GPL6793 (mRNA array). The fetch script is `prep/inspect_geo.py`.
- **Targets:** miRTarBase (strong-assay "Functional MTI") and TargetScan 8.0 sites. The builder is `prep/build_targets.py`.
- **miRNA names:** miRBase mature sequences. The mapping script is `prep/map_mirnas.py`.

## Reproducing

```bash
pip install -r requirements.txt

# 1. data (writes data/raw, data/geo, data/targets, data/mapping, data/normalized)
python prep/feasibility_screen.py
python prep/download_tcga_lihc.py
python prep/inspect_geo.py
python prep/data_audit.py
python prep/map_mirnas.py
python prep/build_targets.py
python prep/normalize_data.py
python prep/tmm_and_batch_check.py
python prep/plate_qc_audit.py

# 2. analyses (each checks its locked plan's hash; each refuses to overwrite existing results,
#    so move data/pilot_v32_results and data/gse22058_replication/results aside first)
python pilot_interaction_v32.py            # TCGA-LIHC, 999 permutations (several hours on 2 cores)
python gse22058_prepare.py
python replicate_gse22058.py               # GSE22058, 999 permutations (about 12 minutes)

# 3. figures
python figures/make_figures.py
```

`--perms N` runs fewer permutations for a quick check. Observed statistics do not depend on N. `--simulate null|coop|strong` runs the pipeline on synthetic data with known signal.

**Seeds:**
- placebo genes 20261029
- decoy pairs 20261031
- TCGA permutations 20261122
- GSE22058 permutations 20261123

**Software at lock:** Python 3.13.18, NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1.

## License

MIT (code). Result tables are derived from public TCGA and GEO data. Please cite the original data sources.

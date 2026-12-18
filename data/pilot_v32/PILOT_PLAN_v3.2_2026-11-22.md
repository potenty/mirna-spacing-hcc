# Pilot analysis plan, v3.2: miRNA cooperation in liver cancer, with a corrected binding-site spacing test

**Author:** Emmanuel
**Drafted:** 2026-11-22
**Replaces:** v3.1 (`data/pilot_v31/PILOT_PLAN_v3.1_2026-11-19.md`), which was never locked or run. This version applies the corrections recommended by the v3.1 audit (`data/pilot_v31_audit/V31_AUDIT_2026-11-20.md`) and three follow-up checks (`data/pilot_v32_checks/V32_CHECKS_2026-11-22.md`). Plans v1–v3.1 are kept unchanged.
**Status:** locked with `python lock_plan_v32.py` (hash and time in `data/pilot_v32/plan_v32_lock.txt`).

No real interaction results had been computed when this plan was written. All design choices used shuffled or synthetic data only.

---

## What changed from v3.1

1. **New spacing test, SPw_st.** It compares close-site and far-site miRNA pairs only within the same gene *and* the same site-count group, and scales the contrast by its own spread. The v3.1 version (SPw) had a 15–17% false-alarm rate when cooperation existed but didn't depend on spacing. SPw_st had 2–8%.
2. **Holm correction across the two tests.** Under no cooperation, any false claim fell from 10.0% to 3.8%.
3. **Decision rule p ≤ 0.05** everywhere, matching the validation (v3.1 said p < 0.05).
4. **New sensitivity analyses:** leave-one-gene-out (PTEN, BCL2L11, SOCS1) for both tests, each with its own permutation p.
5. **New limits recorded:**
   - D3 can't tell pair cooperation apart from a gene-level threshold on total miRNA load.
   - Estimated false-positive rates under hidden programs are recorded.
   - SPw_st's formula standard error is too small under dependence, so it is used only for scaling, never as an interval.
6. **Wording fixed:** spacing uses all TargetScan sites (restricting to conserved sites changes no classes). The "17%" sentence was replaced.
7. **Pre-specified candidate ranking** (section 8b), exploratory, so that candidates aren't picked after seeing results.

## Plain-language summary

**The question:** when two miRNAs share a target gene, is the gene pushed down more than their separate effects add up to? That would be cooperation.

**Test 1 (D3):** compare each target under its real miRNA pair against fake pairs, minus the same comparison in placebo genes. Anything special about the gene or the pair cancels out. A positive result is **"a pair-specific association consistent with cooperation."** It can't rule out:
- a hidden program that lowers targets in step with the real pairs
- a gene that only responds once its total miRNA load passes a threshold

**Test 2 (SPw_st): binding-site spacing.** Lab studies show cooperation is strongest when the two binding sites sit about 13–35 nucleotides apart. Within the same gene, the test compares pairs with close sites against pairs with far sites. It only compares pairs with a similar number of binding sites, because close pairs tend to have more sites. Neither of the two alternatives above has any reason to care about spacing.

**How the two tests are combined:** the result is corrected for running two tests (Holm). Under no cooperation, the chance of any false claim is about 4%.

**Proof** still needs experiments: adding the miRNAs to liver cancer cells, alone and together.

## 1. Hypotheses (directional, fixed in advance)

- **H1:** D3 < 0. Validated shared targets show a target × real-pair-specific interaction, beyond gene-level and pair-level confounding.
- **H2:** SPw_st < 0. Within the same target gene and site-count stratum, that interaction is stronger for miRNA pairs whose binding sites are 13–35 nt apart than for pairs more than 100 nt apart.
- **Testing:** H1 and H2 are tested together with Holm's procedure (section 5). Either can be declared on its own; neither is a gatekeeper for the other.
- **Interpretation:**
  - H1 is a statistical association in bulk tumor data.
  - H2 is the analysis designed to separate cooperation from explanations that don't depend on spacing.
  - Neither establishes mechanism.

## 2. Data (unchanged)

- 367 TCGA-LIHC tumors; TMM log2-CPM (`data/normalized/`).
- Covariates from `data/qc_plate_audit/sample_metadata.csv`.
- Targets: TargetScan 8.0 and miRTarBase Release 11.0 (`data/targets/`).
- Binding-site positions: `data/targets/targetscan_sites.parquet`, all TargetScan sites (111,546; 501 non-conserved). Restricting to conserved sites changes no spacing class.

## 3. Candidate set and spacing (candidate set unchanged; strata new)

- **Tier A:** a strong assay with "Functional MTI" support, plus a TargetScan site.
- **Exclusions:** same-seed pairs and |r| > 0.8.
- **Final set: 2,779 triplets** (1,637 pairs, 306 genes, 93 miRNAs).
- **Spacing class:** minimum distance between any site of miRNA a and any site of miRNA b in that gene's UTR.
  - **close** = 13–35 nt: 155 triplets on 47 genes
  - **far** = more than 100 nt: 2,192 triplets
  - **other** = 432 triplets, not used in spacing tests
- **Site-count stratum (new):** number of sites of miRNA a plus number of sites of miRNA b in the gene, binned 2 / 3 / ≥4.
- **SPw_st cells:** gene × stratum combinations with at least one close and one far triplet. That gives **36 cells on 31 genes, using 127 of the 155 close triplets.**

## 4. Model and statistics

- **Model (unchanged from v3):** per gene × pair, z(gene) ~ cubic terms of z(miR_a) and z(miR_b) + z(miR_a)·z(miR_b) + log2 library sizes + plate. The statistic is the HC3 t-value of the interaction.
- **Placebos:** 5 per target gene (seed 20261029). **Fake pairs:** 3 per real pair (seed 20261031).
- **Per triplet:** DiD = [t(target, real) − mean t(target, fake)] − [mean t(placebos, real) − mean t(placebos, fake)].
- **D3 (H1)** = mean DiD over all 2,779 triplets.
- **SPw_st (H2):**
  - per cell: contrast = mean DiD(close) − mean DiD(far); variance = s²(1/n_close + 1/n_far), where s² is the variance of all that cell's close and far DiDs
  - per gene: cells averaged, weighted by number of close triplets; variances combined with squared weights
  - SPw_st = (mean of gene contrasts) / √(sum of gene variances / G²), with G = 31
  - The standard error assumes independent triplets and is about 18% too small (section 6.3). It only puts genes on a common scale. The p-value comes from the permutation, which keeps the dependence. **It is not a confidence interval.**
- **Descriptive only:**
  - SPw (v3.1 within-gene contrast)
  - SP (pooled close − far)
  - gene-weighted D3
  - per-gene contrasts (`gene_spacing_contrasts.csv`)

## 5. Inference

- **Permutation:** within-plate, 999 permutations, seed 20261122. The miRNA side (values and miRNA library size) is shuffled within plate. Every statistic is recomputed with the identical pipeline.
- **One-sided p** (cooperative direction) = (1 + number of permutations ≤ observed) / 1000.
- **Holm across H1 and H2:**
  - the smaller p is significant if **p ≤ 0.025**
  - if it is, the other is significant if **p ≤ 0.05**
  - equivalently, Holm-adjusted p ≤ 0.05
  - this keeps the chance of any false claim at 5% or below
- **The script reports** raw p, Holm-adjusted p, z (against the permutation null) and the decision.

**Multiplicity decision (made by the author on 2026-11-22, before locking): standard Holm**, as written above.
- **Alternatives considered:** weighted Holm, and fixed sequence with SPw_st first.
- **Trade-off accepted:** Holm protects both claims equally and doesn't make D3 depend on spacing. In return, the spacing test has less power when cooperation is sparse: about 17% / 33% / 60% for 25% of close pairs at 0.05 / 0.10 / 0.15 SD, against 30% / 37% / 77% for the fixed-sequence alternative (`data/pilot_v32_checks/multiplicity_comparison.csv`).

## 6. Validation

### 6.1 False alarms and power of the corrected tests (v3.1 audit, simulation set 8)
- **Design:**
  - 1,400 independent datasets, seed 20261120
  - each built as a within-plate bootstrap of each side, randomly paired, with a signal planted
  - tested exactly as the pipeline tests the real data: miRNA permutation, 39 permutations, one-sided, p ≤ 0.05
- **Uncertainty:** Wilson 95% intervals.
- Full tables: `data/pilot_v31_audit/V31_AUDIT_2026-11-20.md`.

| Scenario | D3 | SPw_st |
|---|---|---|
| Nothing | 2/60 = 3% [1–11] | 4/60 = 7% [3–16] (exact by construction; noise) |
| Linear / saturating / threshold repression | 3% / 0% / 7% | 3% / 7% / 8% |
| Site-dose repression | 2% | 8% [4–18] |
| Cooperation ignoring spacing (random 5%, random 20%, favoring multi-site pairs) | 100% | 2% / 8% / 3% |
| Gene threshold on total miRNA load | **100%** | 0% |
| Hidden program tracking real pairs | **38% [27–49]** (combined with v3.1 validation) | 3% [1–17] |
| Hidden program tracking close-site pairs (stress test) | 37% | 13% [5–30] |
| Spacing cooperation in 40% of close pairs, 0.15 / 0.20 / 0.30 SD | 27% / 50% / 63% | 100% / 100% / 100% |

- **Pooled SPw_st false-alarm rate** over all scenarios where spacing plays no role (excluding the close-site program stress test): **26/480 = 5.4% [3.7–7.8%]**.
- **Multiplicity:** with no cooperation, any false claim came to 24/240 = 10.0% unadjusted and **9/240 = 3.8% with Holm**. Power for spacing cooperation under Holm: 29/30, 30/30 and 30/30.

### 6.2 Number of permutations
- Permutation p-values have exact size at any number of permutations when α(B + 1) is a whole number. That covers both 39 (validation) and 999 (real run).
- On identical datasets, p-values at 39 and 199 permutations correlated at 0.97–0.99.
- The validation's power figures (39 permutations) slightly underestimate power at 999.

### 6.3 Dependence (v3.2 check 1, `data/pilot_v32_checks/dependence_check.txt`)
**Method:** the audit saved each dataset's observed DiDs. Across 100 independent no-signal datasets, the spread of the SPw_st numerator is its true sampling SD. That can be compared with the standard error the formula reports inside each dataset.

**Findings:**
- **The formula's standard error is too small:**
  - true SD / formula SE = **1.18**
  - by gene, median 1.17, range 0.69–2.60 (the miRNA-sharing hubs are worst: BCL2L11 1.95, SOCS1 2.60)
- **Cross-gene dependence adds a little:** genes sharing miRNAs contribute **20%** of the variance through cross-gene covariance (mean cross-gene correlation +0.007).
- **A gene-level standard error doesn't fix it:** its ratio is **1.12**, because it can't capture the cross-gene part. It also had equal or lower power in check 2 (57% vs 77% at the strongest realistic setting), so it isn't used.

**Why this doesn't invalidate the test:**
- The p-value doesn't use the standard error. It compares SPw_st with its own permutation distribution. Shuffling the miRNA side within plate keeps every miRNA's correlation with every other miRNA, and every triplet's link to its genes, so the null reproduces all of this dependence.
- What the test needs is that signals with nothing to do with spacing don't widen or shift SPw_st *relative to that null*. Across the 10 signal scenarios without spacing cooperation, SPw_st's spread was **0.82–0.99×** its no-signal spread, so it never widened. Its mean moved toward cooperation by at most **0.15 null SD**; the one exception is the close-site program stress test (−0.31), already listed as a limit. Saturating repression moved it 0.22 SD the other way, which is conservative.

**Consequence:** the standard error is used only as a scaling factor. Its value is never reported as an interval. Effect uncertainty is reported as the permutation z.

### 6.4 Realistic power: weaker, sparser, heterogeneous cooperation (v3.2 check 2, `data/pilot_v32_checks/sim9_power_summary.csv`)
**Why this check:** the near-100% power in 6.1 came from strong, dense cooperation (fixed 0.15–0.30 SD in 40% of close pairs). This check used weaker, sparser, uneven effects instead.

**Design:**
- Repression 0.20 SD per validated miRNA everywhere.
- Cooperation in a **random subset** of close-site pairs, each with its own strength drawn from an **Exponential distribution** (many small effects, a few large).
- A strength of 0.05 SD is a quarter of one miRNA's repression in these simulations.
- 30 new datasets per scenario (seed 20261122), 39 permutations each, one-sided p ≤ 0.05.

| Cooperation planted | Close pairs affected | D3 | SPw_st | SPw_st under Holm |
|---|---|---|---|---|
| 10% of close pairs, mean 0.05 SD | 16 | 3% | 7% [2–21] | 3% |
| 10% of close pairs, mean 0.10 SD | 16 | 3% | 23% [12–41] | 7% |
| 10% of close pairs, mean 0.15 SD | 16 | 3% | 20% [10–37] | 7% |
| 25% of close pairs, mean 0.05 SD | 39 | 0% | 33% [19–51] | 17% |
| 25% of close pairs, mean 0.10 SD | 39 | 10% | 40% [25–58] | 37% |
| 25% of close pairs, mean 0.15 SD | 39 | 10% | **77% [59–88]** | 43% |
| All close pairs in 3 genes, mean 0.10 SD | 13 | 0% | 17% [7–34] | 7% |
| 25% of close pairs + 5% of far pairs, mean 0.10 SD (spacing preference, not exclusive) | 39 (+110 far) | **87%** | 30% [17–48] | 30% |

**What this means:**
- **The study can detect** spacing-dependent cooperation that is fairly widespread (about a quarter of close pairs) and not tiny (mean about 0.15 SD).
- **It will usually miss** cooperation that is rare (about 16 pairs) or very weak, and cooperation confined to a few genes.
- **So a null result is limited.** It rules out strong, widespread spacing-dependent cooperation, not cooperation in general.
- **Where D3 helps:** when cooperation also occurs at far sites (last row), D3 is the more powerful test.
- **Under Holm,** with 39 permutations, these numbers understate power at 999. With the coarse permutation steps removed (normal approximation, `multiplicity_comparison.csv`), SPw_st under Holm is 60% at 25%/0.15 SD, 33% at 25%/0.10 and 17% at 25%/0.05.
- **The v3.1 statistic** (SPw) had somewhat higher power here (93% at 25%/0.15 SD). It was rejected because of its false alarms when cooperation ignores spacing (15–17%).

**Replication (GSE22058, 96 tumors)** will have less power than TCGA. A non-replication there isn't evidence against a TCGA finding.

### 6.5 End-to-end synthetic test of this script
`pilot_interaction_v32.py` was run three times on synthetic data:
- 999 permutations each
- gene expression shuffled within plate, so there is no real miRNA link
- repression 0.20 SD per validated miRNA
- each run's planted cooperation is given in its row

| Run | Planted cooperation | D3 (raw p / Holm p) | SPw_st (raw p / Holm p) | Plan row |
|---|---|---|---|---|
| `--simulate null` | none | z −0.25; 0.400 / 0.800 | z +0.11; 0.530 / 0.800 | 4 (correct) |
| `--simulate coop` | 39 of 155 close pairs, Exponential(mean 0.10 SD), realised mean 0.079 | z −0.80; 0.209 / 0.209 | z −1.65; **0.061** / 0.122 | 4 (expected about 60% of the time at this strength; section 6.4) |
| `--simulate strong` | 62 of 155 close pairs, 0.30 SD each | z −3.25; 0.001 / **0.002** | z −6.11; 0.001 / **0.002** | 1 (correct) |

- **Strong run:** every leave-one-gene-out analysis stayed significant (p = 0.001 for all six). S2 and S5 agreed in direction and size.
- **Null run:** no sensitivity analysis reached p < 0.2.
- **Realistic run:** the descriptive pooled SP was p = 0.001, while SPw_st wasn't significant. That's the pooled statistic's known bias (it isn't used for decisions), not evidence.
- **Runtime:** about 19 minutes, with all three runs sharing 2 processor cores.

## 7. Interpretation rules (set in advance; "significant" means Holm-adjusted p ≤ 0.05)

| D3 (H1) | SPw_st (H2) | Interpretation |
|---|---|---|
| significant | significant | Pair-specific association, concentrated at close binding sites within genes and site-count strata, as cooperation predicts. The strongest computational support. Top candidates go to replication and experiments. Still not proof of mechanism (limits below). |
| significant | not significant | Pair-specific association consistent with cooperation, but not tied to spacing. Can't be separated from a hidden program aligned with the real pairs (38% false-positive rate in validation) or from a gene-level threshold on total miRNA load. Needs experiments before any mechanistic claim. |
| not significant | significant | Spacing-dependent association within the 31 genes with close and far pairs, after correction for two tests. Reported as a spacing-specific finding. The overall average over all triplets wasn't significant, which is expected when cooperation is limited to the few close-site pairs (D3 power for such cooperation was 0–10% at realistic strengths and 27–63% at strong ones). |
| not significant | not significant | No detectable cooperative association among tier A triplets at n = 367. A valid null result. Section 6.4 sets out which effect sizes it can and can't exclude. |
| D3 z > +1.96 | any | D3 not interpreted: strong repression pushes D3 to the non-cooperative side. SPw_st is still interpreted. |

**Limits:**
- Statistical association in bulk tissue, not mechanism.
- Tumor purity isn't measured; marker scores are proxies.
- "Validated" means in some cell type, not necessarily liver.
- Tier A is an undercount, because miRTarBase names aren't repaired.
- **D3** can't be separated from:
  - a hidden program aligned with the real pairs (38% [27–49%] false positives in validation)
  - a gene-level threshold response to total miRNA load (100%)
- **SPw_st** can't be separated from a hidden program aligned specifically with close-site pairs (13% [5–30%] in a deliberate stress test). Only experiments can rule this out.
- **Close-site structure:**
  - Close triplets have more binding sites (handled by stratification).
  - They share miRNAs more than chance (312 vs 216 shared pairs; handled by the permutation).
  - The close set is small and concentrated: BCL2L11 27, PTEN 19, SOCS1 16 triplets; 16 of the 32 genes with both close and far triplets have only one close triplet.
- **Spacing data:** spacing uses TargetScan's representative UTR.
- **Under strong repression,** D3 is conservative and may miss real cooperation.
- **Power is limited at realistic effect sizes** (6.4). A null result rules out widespread, moderate spacing-dependent cooperation, not rare or weak cooperation.

## 8. Sensitivity analyses (descriptive)

**With their own permutation p** (computed in the same 999 permutations):
- **S0:** gene-weighted D3
- **S4:** D3 without PTEN; without BCL2L11; without SOCS1 (one at a time)
- **S6:** unstudentized within-gene SPw (v3.1 statistic)
- **S7:** pooled SP
- **S8:** SPw_st without PTEN; without BCL2L11; without SOCS1 (one at a time)

**z against the primary permutation null** (single refit):
- **S1:** composition marker scores (immune: PTPRC, CD3E, CD163, LYZ; CD68 is in the code's list but absent from the expression data, so it is dropped automatically; stromal: COL1A1, COL1A2, COL3A1, DCN, LUM; endothelial: PECAM1, VWF, CDH5, KDR)
- **S1b:** program scores (proliferation: MKI67, TOP2A, CCNB1, MCM2, since BIRC5 is absent from the data; hepatocyte differentiation: ALB, APOA1, CYP3A4, TF, HP)
- **S2:** exclude the 13 QC-flagged tumors
- **S5:** add source site (sites with fewer than 5 tumors pooled)

Sensitivity analyses don't change the primary decision. If one reverses the direction or the significance of a primary result, that is reported as fragility.

## 8b. Candidate ranking (exploratory; not a test of H1 or H2)

**Purpose:** pick out candidate triplets and miRNA pairs for replication and future experiments. It is decided in advance so that the ranking isn't chosen after seeing results.
- **Per triplet:** one-sided permutation p from the same 999 permutations (DiD at or below the observed value). Benjamini–Hochberg q across all 2,779 triplets. Ranked by p, ties broken by more negative DiD (`candidate_triplets.csv`).
- **Per miRNA pair:** mean DiD over all of the pair's tier A shared targets. Its permutation p comes from the same permutations; BH q across all 1,637 pairs. Ranked the same way (`candidate_pairs.csv`).
- **Reporting:**
  - the top 15 triplets and top 10 pairs, plus the number with q ≤ 0.10
  - candidates are described as **associations to prioritize for testing**, never as cooperating pairs
  - a candidate with q > 0.10 is reported as unconfirmed
- **Caveats:**
  - With 999 permutations the smallest possible p is 0.001.
  - Triplets that share a miRNA are correlated, so neighbors of a true candidate can also rank high.
  - Ranks are noisy at this sample size.
- **Synthetic check** (strong mode, 99 permutations, `data/pilot_v32_checks/candidate_check_strong/`): 14 of the top 15 ranked triplets were planted cooperative triplets, as were 43 of the top 100 (62 planted in total). Several of the remaining high-ranked triplets shared a miRNA with a planted one.

## 9. Replication (stage 2)

- GSE22058 tumors (96), with the same D3 and SPw_st design, Holm and one-sided permutation tests.
- Never pooled with TCGA.
- Specified in a dated addendum before it is run.

## 10. Running

- **Reproducibility:** `data/pilot_v32/reproducibility_manifest.txt` records the SHA-256 of every script and input file, the seeds and the software versions at lock time. Rerunning the synthetic test with the final script and the same seeds reproduced the earlier results exactly (`data/pilot_v32_checks/reproducibility_rerun_null/`).
- **Lock:** `python lock_plan_v32.py`. Note the hash and time in the notebook.
- **Run:** `python pilot_interaction_v32.py`. It takes about 20–30 minutes, and refuses to run if the plan is unlocked or has changed.
- **Outputs:** `data/pilot_v32_results/`, never overwritten.
  - `pilot_log.txt`
  - `triplet_did.csv`
  - `gene_spacing_contrasts.csv`
  - `candidate_triplets.csv` and `candidate_pairs.csv` (section 8b)
  - `permutation_null.csv`
  - `sensitivity_summary.csv`
  - `versions.txt`
- **Synthetic tests** (no lock needed; outputs go to `data/pilot_v32_results_SIMULATED_<mode>/`, never overwritten):
  - `python pilot_interaction_v32.py --simulate null`
  - `python pilot_interaction_v32.py --simulate coop`
  - `python pilot_interaction_v32.py --simulate strong`

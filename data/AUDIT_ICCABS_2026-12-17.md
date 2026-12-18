# Final methodological audit: ICCABS miRNA spacing manuscript (2026-12-17)

**Scope.** Every check here is retrospective. No locked hypothesis, test, threshold or pre-specified analysis was changed. The pre-audit manuscript is kept as a fallback (`fallback_pre_audit/`).

**Bottom line.** All reported statistics reproduce from the saved outputs, and both locked analyses reproduce exactly from the data. No result changed. The edits narrow four claims that went slightly beyond the evidence, and add precision on methods and uncertainty.

## 1. Calibration, simulations and permutations

All rates below were recomputed from the raw simulation tables. Wilson 95% intervals are in brackets.

| Quantity | Reported | Recomputed | Source |
|---|---|---|---|
| Spacing test, false positives pooled over scenarios without spacing dependence (excluding the close-site stress test) | 26/480 = 5.4% [3.7–7.8] | 26/480 = 5.4% [3.7–7.8] | pilot_v31_audit/sim8_summary.csv |
| Any false claim under Holm, no cooperation | 9/240 = 3.8% | 9/240 = 3.8% [2.0–7.0] | sim8_joint_decisions.csv |
| Spacing test, close-site program stress test | 13% | 4/30 = 13.3% [5.3–29.7] | sim8_summary.csv |
| D3 fooled by a program tracking the real pairs | 38% | 30/80 = 37.5% [27.7–48.5] (two simulation rounds combined) | V31 audit §7 |
| D3, gene-level load threshold | 100% | 30/30 | sim8_summary.csv |
| GSE22058 spacing test, no signal | 5/90 = 6% | 5/90 = 5.6% [2.4–12.4] | sim10/*.csv |
| GSE22058 power, realistic / strong | 10–17% / 93% | 3/30, 5/30 / 28/30 | sim10/*.csv |
| TCGA power, spacing test | 7–77% | 7–77% unadjusted; 3–43% under Holm | sim9_power_summary.csv |
| Formula SE too small under dependence | about 18% | ratio 1.18 | dependence_check.txt |
| TCGA permutation p | 0.035 | 34 of 999 null values at or below the observed value, so p = 0.035; Monte Carlo interval 0.025–0.048; z = −1.75 | permutation_null.csv |
| GSE22058 permutation p | 0.028 | 27 of 999, so p = 0.028; Monte Carlo interval 0.019–0.040; z = −1.87 | permutation_null.csv |
| Holm-adjusted p, TCGA | 0.070 | 0.070 | computed |
| Combined z | −2.41 | −2.41 (√n weights); −2.56 with equal weights | computed |

The null distributions are close to normal (skew 0.03 in TCGA and −0.16 in GSE22058), so the z-scores are reasonable summaries. Decisions rest on the permutation p-values.

**Not stated in the paper before, now added:**
- The simulations used 39 permutations each. Test size does not depend on this, and power is slightly underestimated.
- D3 had a 10% false-positive rate (9/90) under no signal in GSE22058. This is one reason D3 was descriptive there, and it does not affect the primary test.

## 2. Reproducibility

- **Locked plans:** the SHA-256 hashes of both plans match their lock records.
- **Manifests:** all 16 files in the TCGA manifest (code and inputs) and all 19 in the R1 manifest match their recorded hashes.
- **Seeds:**
  - placebos 20261029
  - fake pairs 20261031
  - TCGA permutations 20261122
  - GSE22058 permutations 20261123
- **Software:** Python 3.13.18, NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1. These are identical in this workspace and in both manifests.
- **Rerun:**
  - **Setup:** both locked scripts were rerun in a scratch copy with 19 permutations. The scripts refused to overwrite the locked results, which is the intended guard.
  - **Result:** all 2,779 TCGA and 2,601 GSE22058 per-triplet DiDs were identical to the locked runs (maximum difference 0).
  - **Observed statistics:** the TCGA D3 (−0.0042), SPw_st (−1.8647) and sensitivity statistics were identical. Only the permutation z and p values changed, as expected with 19 permutations.
- **Data source:** confirmed from `download_tcga_lihc.py`. The data come from the NCI GDC API, as BCGSC miRNA isoform quantification summed to mature miRNAs and STAR gene counts. This is now stated in the Methods.

## 3. Sensitivity analyses and numerical consistency

An automated check compared 16 groups of numbers in the manuscript against the result logs:
- D3 and SPw_st in both cohorts
- the Holm-adjusted p
- the leave-one-gene-out p and z values
- the four adjustment and exclusion analyses
- the batch and patient exclusions
- the combined z and the BH q
- the Table 1 counts
- the family-2 candidates
- the calibration figures

All 16 passed.

## 4. Interpretation: DiD, dependence, cross-cohort evidence

- **DiD:** cancels effects that belong to the gene or to the pair. The spacing contrast is the mechanistic test, because D3 is fooled by confounders that ignore spacing.
- **Dependence:** handled by permuting whole miRNA profiles. The formula SE only sets the scale, and no interval is built from it. The paper says both.
- **Cross-cohort evidence:** one significant pre-specified test (p = 0.028) after a TCGA lead that did not survive Holm. Gene- and triplet-level agreement is at chance. "Independent support for a suggestive association" is the correct level, and the paper keeps it.

## 5. Claims narrowed in the manuscript

1. **"Holding false-positive rates near 5% under confounding scenarios"** now reads "the spacing test's false-positive rate at 5.4% across simulated scenarios without spacing dependence".
2. **"Was not driven by any single gene"** now reads "kept its direction when each of four pre-specified genes was removed (z −1.65 to −2.14)". Only four genes were tested, and removing SOCS1 gave p = 0.052.
3. **"Overall pair-specific interaction was absent"** now reads "No overall pair-specific interaction was detected". A null result is not proof of absence.
4. **"First … evidence that the spacing rule leaves a signature"** now reads "first pre-specified, cross-platform test to support a signature". A single replication test supports the pattern but does not establish it.
5. **Conclusion:** "identifies where experimental tests … are most likely to succeed" now reads "points experimental tests … toward close-site pairs". Gene-level agreement was at chance, so the data cannot rank specific pairs.

## 6. Precision added

- **Exact matching rules:**
  - placebo genes come from the same decile of mean and of SD of expression
  - decoy pairs are the nearest in pair correlation, mean expression and skewness, and target none of the gene's placebos
- **Monte Carlo interval:** added for the GSE22058 permutation p-value (0.019–0.040).
- **Power under Holm:** 3–43% in TCGA.
- **Combined z:** now labeled as not a planned test.
- **Reproducibility sentence:** manifests, versions and the retrospective rerun.

To stay at 10 pages:
- four sentences were tightened
- the peripheral Liu 2020 citation was dropped
- journal names were abbreviated

## Unchanged

- hypotheses, test statistics, thresholds, multiplicity families
- all results, Tables 1–2, Figures 1–3

# Pilot v3.2 results: TCGA-LIHC, real data

**Run:** 2026-11-22 23:19:21, 999 within-plate permutations (seed 20261122), 367 tumors.
**Plan:** `data/pilot_v32/PILOT_PLAN_v3.2_2026-11-22.md`, locked 23:19:17, sha256 `0e50deb72d2dfbc2d39b5aade9c0d9d79863a41cab9ee73d02cc80a5e5903977`. The script checked the hash before running.
**Raw outputs:** `data/pilot_v32_results/` (log, per-triplet DiDs, permutation null, gene contrasts, candidates, sensitivity analyses, versions).

Everything below is **statistical association in bulk tumor tissue**. None of it shows that any miRNAs cooperate molecularly.

---

## 1. Primary result

| Hypothesis | Statistic | Null mean (SD) | z | One-sided p | Holm-adjusted p | Decision |
|---|---|---|---|---|---|---|
| H1: pair-specific interaction | D3 = −0.0042 | −0.0021 (0.047) | −0.05 | 0.490 | 0.490 | not rejected |
| H2: stronger at close sites (within gene and site-count stratum) | SPw_st = −1.865 | +0.033 (1.08) | −1.75 | 0.035 | **0.070** | not rejected |

**Plan section 7, row 4:** no detectable cooperative association among tier A triplets at n = 367.

- **D3** is essentially zero. The real pairs show no more interaction on their shared targets than fake pairs do, once placebo genes are subtracted.
- **SPw_st** points the cooperative way: close-site pairs show more negative DiD than far-site pairs within the same gene and site-count stratum. Its raw p = 0.035 doesn't survive Holm (needs ≤ 0.025 at the first step), so under the locked rule it is **not significant**. It is reported as a weak, directional lead, not a finding.
- **What the null result rules out** (power from plan section 6.4): strong, widespread spacing-dependent cooperation, the kind that would have been detected most of the time. It does **not** rule out cooperation that is rare, weak, or limited to a few genes. Power for those settings was 7–40%.

## 2. What drives SPw_st (descriptive)

`gene_spacing_contrasts.csv`, 31 genes:
- **Direction is split almost evenly.** 15 genes have a negative (cooperative-direction) contrast and 16 a positive one.
- **The overall tilt comes from a few large negative contrasts, each from a single close-site triplet:**
  - TET2 (−5.95)
  - FOXP1 (−3.42)
  - FOXO3 (−3.30)
  - CDKN1B (−2.82; 2 close triplets)
- **Largest positive contrasts:** SOX5 (+2.67), SMAD5 (+2.58), ZEB1 (+1.87).
- **Pre-specified leave-one-gene-out** for the three largest close-set genes barely changes it:
  - without PTEN: p = 0.033
  - without BCL2L11: p = 0.036
  - without SOCS1: p = 0.038
- **Post hoc, descriptive only** (not in the plan; `posthoc_descriptives.txt`):
  - without TET2: SPw_st z drops from −1.75 to **−1.14**
  - without FOXP1: −1.45
  - without FOXO3: −1.43
- **So the lead is fragile.** It depends mostly on one triplet: TET2 with miR-26a-5p + miR-125b-5p, sites 31 nt apart.

## 3. Sensitivity analyses (pre-specified, descriptive)

| Analysis | D3 | SPw_st |
|---|---|---|
| Primary | z −0.05 (p 0.49) | z −1.75 (p 0.035) |
| S0 gene-weighted D3 | z −1.32 (p 0.093) | n/a |
| S4 D3 without PTEN / BCL2L11 / SOCS1 | p 0.31 / 0.66 / 0.50 | n/a |
| S8 SPw_st without PTEN / BCL2L11 / SOCS1 | n/a | p 0.033 / 0.036 / 0.038 |
| S6 unstudentized SPw (v3.1 statistic) | n/a | z −1.41 (p 0.080) |
| S7 pooled SP (known to be biased; descriptive) | n/a | z −2.47 (p 0.006) |
| S1 plus composition scores | z −0.39 | z −1.51 |
| S1b plus program scores | z +0.06 | z −2.12 |
| S2 excluding 13 QC-flagged tumors | z −0.97 | z −2.39 |
| S5 plus source site | z −0.23 | z −1.72 |

- **D3** is null in every analysis.
- **SPw_st stays in the cooperative direction in every analysis,** with z between −1.51 and −2.39.
- **Not for interpretation:** the pooled SP's small p is the bias the v3.1 audit documented, so it's ignored. The sensitivity z-values are against the primary null, so they are descriptive and aren't tests.
- **No sensitivity analysis reverses a primary result,** so there is no fragility under the plan's definition. The TET2 dependence above is a separate, post hoc observation.

## 4. Candidate miRNA pairs (exploratory, plan section 8b)

**No triplet and no miRNA pair reaches BH q ≤ 0.10.**
- **Smallest q:** 0.146 for triplets, 0.172 for pairs.
- **Every candidate below is unconfirmed:** an association to prioritize for testing, not a cooperating pair.
- **Per-triplet p-values** run heavy in *both* tails: 9.2% at p ≤ 0.05 in the cooperative direction and 8.7% at p ≥ 0.95 in the opposite direction, against about 5% each for independent tests. That pattern comes from correlation between triplets that share miRNAs, not from an excess of cooperation.

**Top triplets overall** (`candidate_triplets.csv`; all p = 0.001, the floor; q = 0.146):

| Rank | Gene | miRNA pair | DiD | Site spacing |
|---|---|---|---|---|
| 1 | HIF1A | miR-20a-5p + miR-155-5p | −6.04 | other (62 nt) |
| 2 | BCL2L11 | miR-148a-3p + miR-181a-5p | −5.80 | far (3,788 nt) |
| 3 | TET2 | miR-26a-5p + miR-125b-5p | −5.56 | **close (31 nt)** |
| 4 | HIF1A | miR-17-5p + miR-199a-5p | −5.02 | far (927 nt) |
| 5 | PTEN | miR-148a-3p + miR-10a-5p | −4.67 | far (2,094 nt) |
| 6 | DICER1 | miR-103a-3p + miR-130b-3p | −4.30 | other (59 nt) |
| 7 | XIAP | miR-192-5p + miR-181a-5p | −4.14 | far (4,459 nt) |
| 8 | PTEN | miR-22-3p + miR-181a-5p | −4.10 | far (1,621 nt) |
| 9 | MAFB | miR-148a-3p + miR-155-5p | −4.08 | far (990 nt) |
| 10 | GRHL1 | miR-100-5p + miR-125a-5p | −4.06 | **close (16 nt)** |

Most of these have sites far apart, where the binding-site cooperation model doesn't apply. Associations at far sites, if real, would need another explanation, such as shared upstream regulation.

**Top close-site triplets** (the ones the cooperation model actually predicts):

| Gene | miRNA pair | Spacing | DiD | p | q |
|---|---|---|---|---|---|
| TET2 | miR-26a-5p + miR-125b-5p | 31 nt | −5.56 | 0.001 | 0.146 |
| GRHL1 | miR-100-5p + miR-125a-5p | 16 nt | −4.06 | 0.001 | 0.146 |
| FOXP1 | miR-19a-3p + miR-34a-5p | 26 nt | −3.77 | 0.001 | 0.146 |
| PTEN | miR-23a-3p + miR-148a-3p | 25 nt | −3.12 | 0.004 | 0.247 |
| DICER1 | let-7b-5p + miR-130a-3p | 20 nt | −3.58 | 0.008 | 0.285 |

Close triplets at p ≤ 0.05: 19 of 155 (12.3%), against 9.1% for far triplets.

**Top miRNA pairs across shared targets** (`candidate_pairs.csv`; q = 0.172):

| Pair | Shared targets | Mean DiD |
|---|---|---|
| miR-192-5p + miR-181a-5p | XIAP | −4.14 |
| miR-148a-3p + miR-181a-5p | BCL2L11, KLF6, PTEN | −4.06 |
| miR-22-3p + miR-181b-5p | CREB1, PTEN, SIRT1 | −3.92 |
| miR-103a-3p + miR-130b-3p | DICER1, PTEN | −3.64 |
| miR-21-5p + miR-10a-5p | TIAM1 | −3.39 |
| miR-19a-3p + miR-34a-5p | CCND1, FOXP1 | −3.01 |
| miR-100-5p + miR-125a-5p | GRHL1, ZBTB7A | −2.91 |

## 5. What can and can't be said

- **Can:** in 367 liver tumors, under a locked, pre-validated design, there was no detectable pair-specific cooperative association overall (D3). There was a weak, non-significant tendency for close-site pairs to show stronger joint repression than far-site pairs within the same gene. That tendency depends mostly on one triplet (TET2 / miR-26a + miR-125b).
- **Can:** the design would usually have detected strong, widespread spacing-dependent cooperation, so that scenario is unlikely in this data.
- **Can't:** say that any miRNA pair cooperates, that cooperation is absent, or that the TET2, GRHL1 or FOXP1 candidates are real. None passed false-discovery control, and all are bulk-tissue associations.
- **Can't:** present the raw SPw_st p = 0.035 as significant. The Holm decision was made before the data were seen, and under it the result is not significant.

## 6. Reasonable next steps (none run)

1. **Replication in GSE22058 (96 tumors).** Write and lock the dated addendum first. Power is lower there, so a non-replication isn't evidence against anything.
2. **Outside evidence for the top close-site candidates** (TET2 / miR-26a + miR-125b; GRHL1 / miR-100 + miR-125a; FOXP1 / miR-19a + miR-34a). Check public miRNA-transfection datasets (GEO) to see whether each miRNA alone lowers that target in cells. This is an independent check, not a test of cooperation.
3. **Experiment, if a lab is available:** transfect each miRNA alone and both together, with a reporter carrying the close-site UTR region and a version with the sites mutated. Only an experiment like this can test cooperation.

## 7. Reproducibility

- **Before locking:**
  - the plan-vs-code check passed 40/40
  - a rerun with the final script and the same seeds reproduced the synthetic results exactly
  - the manifest records hashes of the plan, every script and every input (`data/pilot_v32/reproducibility_manifest.txt`)
- **Software:** Python 3.13.18, numpy 2.5.3, pandas 3.0.5.
- **Runtime:** about 12 minutes (23:19:21–23:31:05).

"""
TMM normalization for TCGA-LIHC + batch-effect check (workflow step 3, addendum).

Why: the normalization audit showed that CPM (library-size scaling) leaves a
systematic tumor-vs-normal composition difference. TMM (Robinson & Oshlack 2010,
as implemented in edgeR::calcNormFactors) corrects for this.

Adds NEW files only; nothing existing is overwritten.

TMM details (edgeR method "TMM", default settings):
  - computed on the expressed features: miRNAs passing CPM>=1, genes passing CPM>=1
    (the same filters already recorded in tcga_*_features.csv)
  - library sizes = column sums of those features
  - reference sample = sample whose upper-quartile proportion is closest to the mean
  - trim 30% of log-ratios (M) and 5% of mean abundances (A), precision-weighted mean
  - factors scaled to geometric mean 1
  - output: log2(TMM-CPM + 1), same pseudo-count as the existing CPM files

Batch check (reported only, nothing removed or corrected):
  PCA of TMM log2-CPM; share of each top PC explained (R^2) by tissue,
  tissue source site (barcode field 2) and sequencing plate (aliquot field 6).

Outputs (data/normalized/):
  tcga_mirna_log2tmmcpm.parquet     expressed miRNAs (CPM>=1) x 417
  tcga_mrna_log2tmmcpm.parquet      expressed genes (CPM>=1) x 417
  tcga_tmm_factors.csv              per-sample library sizes and TMM factors
  batch_check_pcs.csv               PC scores + sample annotations
  batch_check.png                   PCA plots
  tmm_batch_report.txt              everything printed on screen
"""

import hashlib
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

TCGA = os.path.join("data", "tcga_lihc")
NORM = os.path.join("data", "normalized")
AUDIT = os.path.join("data", "audit")

_log = None   # opened in main(), so importing this file never touches the report


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t)
    if _log:
        _log.write(t + "\n")


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


# ------------------------------------------------------------------ TMM
def tmm_factors(counts, logratio_trim=0.3, sum_trim=0.05, a_cutoff=-1e10):
    """edgeR calcNormFactors(method='TMM') with default arguments.
    counts: features x samples (non-negative). Returns (factors, reference sample)."""
    x = counts.to_numpy(dtype=float)
    lib = x.sum(axis=0)
    f75 = np.quantile(x, 0.75, axis=0) / lib
    ref = int(np.argmin(np.abs(f75 - f75.mean())))
    obs_ref, n_ref = x[:, ref], lib[ref]
    out = np.empty(x.shape[1])
    for j in range(x.shape[1]):
        obs, n_obs = x[:, j], lib[j]
        with np.errstate(divide="ignore", invalid="ignore"):
            log_r = np.log2((obs / n_obs) / (obs_ref / n_ref))
            abs_e = (np.log2(obs / n_obs) + np.log2(obs_ref / n_ref)) / 2
            v = (n_obs - obs) / n_obs / obs + (n_ref - obs_ref) / n_ref / obs_ref
        fin = np.isfinite(log_r) & np.isfinite(abs_e) & (abs_e > a_cutoff)
        log_r, abs_e, v = log_r[fin], abs_e[fin], v[fin]
        if np.max(np.abs(log_r)) < 1e-6:
            out[j] = 1.0
            continue
        n = len(log_r)
        lo_l, hi_l = np.floor(n * logratio_trim) + 1, n + 1 - (np.floor(n * logratio_trim) + 1)
        lo_s, hi_s = np.floor(n * sum_trim) + 1, n + 1 - (np.floor(n * sum_trim) + 1)
        rl, rs = rankdata(log_r), rankdata(abs_e)
        keep = (rl >= lo_l) & (rl <= hi_l) & (rs >= lo_s) & (rs <= hi_s)
        f = np.sum(log_r[keep] / v[keep]) / np.sum(1 / v[keep])
        out[j] = 2 ** (0 if np.isnan(f) else f)
    out = out / np.exp(np.mean(np.log(out)))
    return pd.Series(out, index=counts.columns), counts.columns[ref]


def log2_tmm_cpm(counts, factors):
    eff = counts.sum(axis=0) * factors
    return np.log2(counts / eff * 1e6 + 1).astype("float32"), eff


# ------------------------------------------------------------------ PCA / batch
def pca(mat, n=5):
    """mat: features x samples. Centers features; returns scores (samples x n) and % variance."""
    x = mat.to_numpy(dtype=float).T
    x = x - x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2)
    scores = pd.DataFrame(u[:, :n] * s[:n], index=mat.columns,
                          columns=[f"PC{i + 1}" for i in range(n)])
    return scores, var[:n] * 100


def r2(y, groups):
    """Adjusted R^2 of a one-way ANOVA: share of variance in y explained by a categorical
    factor, corrected for the number of groups (a factor with many levels explains some
    variance by chance alone; adjusted R^2 is ~0 when the factor explains nothing)."""
    y = np.asarray(y, float)
    g = pd.Series(np.asarray(groups)).fillna("NA").to_numpy()
    n, k = len(y), len(np.unique(g))
    tot = np.sum((y - y.mean()) ** 2)
    within = sum(np.sum((y[g == lv] - y[g == lv].mean()) ** 2) for lv in np.unique(g))
    raw = 1 - within / tot
    return 1 - (1 - raw) * (n - 1) / (n - k)


def batch_table(scores, var, ann, factors, label):
    say(f"\n  {label}")
    say(f"    {'PC':<5}{'% var':>7}" + "".join(f"{f:>12}" for f in factors))
    rows = []
    for i, pc in enumerate(scores.columns):
        vals = [r2(scores[pc], ann.loc[scores.index, f]) for f in factors]
        rows.append([pc, var[i]] + vals)
        say(f"    {pc:<5}{var[i]:>6.1f}%" + "".join(f"{v:>12.2f}" for v in vals))
    return rows


def main():
    global _log
    _log = open(os.path.join(NORM, "tmm_batch_report.txt"), "w", encoding="utf-8")
    for p in (os.path.join(TCGA, "mirna_mature_counts.parquet"), os.path.join(TCGA, "mrna_counts.parquet"),
              os.path.join(NORM, "tcga_mirna_features.csv"), os.path.join(NORM, "tcga_mrna_features.csv"),
              os.path.join(NORM, "tcga_samples.csv"), os.path.join(AUDIT, "tcga_aliquots.csv")):
        if not os.path.exists(p):
            sys.exit(f"Missing {p}. Run the earlier scripts first.")

    sheet = pd.read_csv(os.path.join(NORM, "tcga_samples.csv"))
    samples = sheet["sample"].tolist()
    mi = pd.read_parquet(os.path.join(TCGA, "mirna_mature_counts.parquet"))[samples]
    mr = pd.read_parquet(os.path.join(TCGA, "mrna_counts.parquet"))[samples]
    fmi = pd.read_csv(os.path.join(NORM, "tcga_mirna_features.csv"), index_col="mimat")
    fmr = pd.read_csv(os.path.join(NORM, "tcga_mrna_features.csv"), index_col="gene_id")
    tissue = sheet.set_index("sample")["tissue"]
    tum, nor = tissue.index[tissue == "tumor"], tissue.index[tissue == "normal"]

    header("1. TMM NORMALIZATION (TCGA-LIHC)")
    results = {}
    for label, counts, feat, col in [("miRNA", mi, fmi, "pass_cpm1"), ("mRNA", mr, fmr, "pass_cpm1")]:
        expressed = counts.loc[feat.index[feat[col]]]
        f, ref = tmm_factors(expressed)
        logm, eff = log2_tmm_cpm(expressed, f)
        results[label] = (expressed, f, logm, eff, ref)
        say(f"  {label}: {expressed.shape[0]} expressed features; reference sample {ref}")
        say(f"    TMM factors: min {f.min():.3f}  median {f.median():.3f}  max {f.max():.3f}")
        say(f"    median factor: tumor {f[tum].median():.3f} | normal {f[nor].median():.3f}")
        assert np.isfinite(f).all() and (f > 0).all()
        assert not logm.isna().any().any()

    k = "MIMAT0000421"
    old = np.log2(mi.loc[k] / mi.sum(axis=0) * 1e6 + 1)
    new = results["miRNA"][2].loc[k]
    say("\n  Effect on a known example (miR-122, tumor minus normal mean, log2):")
    say(f"    CPM (existing file): {old[tum].mean() - old[nor].mean():+.3f}")
    say(f"    TMM (new file):      {new[tum].mean() - new[nor].mean():+.3f}")

    results["miRNA"][2].to_parquet(os.path.join(NORM, "tcga_mirna_log2tmmcpm.parquet"))
    results["mRNA"][2].to_parquet(os.path.join(NORM, "tcga_mrna_log2tmmcpm.parquet"))
    fac = pd.DataFrame({
        "sample": samples, "patient": sheet["patient"], "tissue": sheet["tissue"],
        "mirna_lib_expressed": results["miRNA"][0].sum(axis=0).values,
        "mirna_tmm_factor": results["miRNA"][1].values,
        "mirna_effective_lib": results["miRNA"][3].values,
        "mrna_lib_expressed": results["mRNA"][0].sum(axis=0).values,
        "mrna_tmm_factor": results["mRNA"][1].values,
        "mrna_effective_lib": results["mRNA"][3].values,
    })
    fac.to_csv(os.path.join(NORM, "tcga_tmm_factors.csv"), index=False)
    say(f"  reference samples: miRNA {results['miRNA'][4]}, mRNA {results['mRNA'][4]}")

    header("2. BATCH CHECK (PCA on TMM log2-CPM; reported only)")
    ali = pd.read_csv(os.path.join(AUDIT, "tcga_aliquots.csv")).set_index("sample").loc[samples]
    ann = pd.DataFrame(index=samples)
    ann["tissue"] = tissue
    ann["site"] = [s.split("-")[1] for s in samples]
    ann["mirna_plate"] = ali["mirna_aliquot"].str.split("-").str[5].values
    ann["mrna_plate"] = ali["mrna_aliquot"].str.split("-").str[5].values
    ann["qc_flag"] = (sheet.set_index("sample")["mirna_qc_flag"] | sheet.set_index("sample")["mrna_qc_flag"])
    say(f"  sites: {ann['site'].nunique()}; miRNA plates: {ann['mirna_plate'].nunique()}; "
        f"mRNA plates: {ann['mrna_plate'].nunique()}")
    say("  Values below = adjusted R^2: share of each PC's variance explained by the factor beyond")
    say("  what its number of groups would explain by chance (0 = nothing; 1 = everything).")
    say("  Caution: site and plate overlap with each other, and sites differ in how many normals")
    say("  they contributed, so tissue, site and plate effects are not fully separable.")

    mi10 = results["miRNA"][2].loc[fmi.index[fmi["pass_cpm10"]].intersection(results["miRNA"][2].index)]
    mrl = results["mRNA"][2]
    mr_top = mrl.loc[mrl.var(axis=1).sort_values(ascending=False).index[:2000]]
    all_pcs = {}
    for lab, mat, plate in [("miRNA (CPM>=10)", mi10, "mirna_plate"), ("mRNA (top 2,000 variable)", mr_top, "mrna_plate")]:
        for subset, cols in [("all samples", samples), ("tumors only", list(tum))]:
            sc, var = pca(mat[cols])
            facs = ["tissue", "site", plate] if subset == "all samples" else ["site", plate]
            batch_table(sc, var, ann, facs, f"{lab}, {subset}")
            if subset == "all samples":
                all_pcs[lab] = (sc, var)
    flagged = ann[ann["qc_flag"]]
    say(f"\n  QC-flagged samples by site: {flagged['site'].value_counts().to_dict()} "
        f"(site sizes: {ann.loc[ann['site'].isin(flagged['site']), 'site'].value_counts().to_dict()})")

    pcs = ann.copy()
    for lab, (sc, _) in all_pcs.items():
        tag = "mirna" if lab.startswith("miRNA") else "mrna"
        for c in ["PC1", "PC2", "PC3"]:
            pcs[f"{tag}_{c}"] = sc[c]
    pcs.reset_index(names="sample").to_csv(os.path.join(NORM, "batch_check_pcs.csv"), index=False)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 2, figsize=(11, 9))
        top_sites = ann["site"].value_counts().index[:6]
        site_col = ann["site"].where(ann["site"].isin(top_sites), "other")
        palette = dict(zip(list(top_sites) + ["other"],
                           ["#1b6f7a", "#c2571a", "#6a4c93", "#2f8f4e", "#b5179e", "#8a6d1d", "#9aa5a7"]))
        for row, (lab, (sc, var)) in enumerate(all_pcs.items()):
            ax = axes[row, 0]
            for t, colr in [("tumor", "#d98a5f"), ("normal", "#1f3a93")]:
                m = ann["tissue"] == t
                ax.scatter(sc.loc[m, "PC1"], sc.loc[m, "PC2"], s=12, alpha=.75, c=colr, label=t, edgecolors="none")
            ax.set_title(f"{lab}: colored by tissue", fontsize=10)
            ax.legend(fontsize=8, frameon=False)
            ax = axes[row, 1]
            for s in palette:
                m = site_col == s
                ax.scatter(sc.loc[m, "PC1"], sc.loc[m, "PC2"], s=12, alpha=.75, c=palette[s], label=s, edgecolors="none")
            ax.set_title(f"{lab}: colored by tissue source site", fontsize=10)
            ax.legend(fontsize=7, frameon=False, ncol=2, title="site", title_fontsize=7)
            for a in axes[row]:
                a.set_xlabel(f"PC1 ({var[0]:.1f}% of variation)")
                a.set_ylabel(f"PC2 ({var[1]:.1f}% of variation)")
                a.spines[["top", "right"]].set_visible(False)
        fig.suptitle("TCGA-LIHC batch check (TMM log2-CPM)", fontsize=12)
        fig.tight_layout()
        fig.savefig(os.path.join(NORM, "batch_check.png"), dpi=150)
        say("\n  saved batch_check.png")
    except ImportError:
        say("\n  matplotlib not installed: plot skipped (numbers above are complete)")

    say("\nNo samples removed and no batch correction applied. Decisions belong in the locked plan.")
    _log.close()


if __name__ == "__main__":
    main()

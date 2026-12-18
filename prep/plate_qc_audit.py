"""
Sequencing-plate QC and confounding audit for TCGA-LIHC (before the pilot).

Reads existing files only; writes everything to data/qc_plate_audit/.
No samples are removed and no batch correction is applied.

Inputs
  data/normalized/tcga_samples.csv          sample sheet (+ QC flags, library sizes)
  data/normalized/tcga_tmm_factors.csv      TMM factors
  data/normalized/tcga_mirna_log2tmmcpm.parquet / tcga_mrna_log2tmmcpm.parquet
  data/normalized/tcga_mirna_features.csv   (CPM>=10 flags)
  data/audit/tcga_aliquots.csv              aliquot barcodes (plate = barcode field 6,
                                            source site = sample barcode field 2)

Expression representations (fixed in advance)
  miRNA: TMM log2-CPM of the 224 miRNAs passing CPM>=10
  mRNA : TMM log2-CPM of the 2,000 most variable expressed genes
         (same choice as the earlier batch check; avoids thousands of gene-level tests)
  Features are centered (not scaled) before multivariate analysis.

Statistics
  Multivariate variance partition (PERMANOVA-equivalent on Euclidean distance):
    R2 of nested linear models; partial effects tested with restricted permutations
    (plate permuted within tissue; tissue permuted within plate), 999 permutations;
    effect size = R2 and excess R2 over the permutation-null mean (chance level for
    many-level factors); 95% leave-one-plate-out cluster jackknife intervals.
  Paired analysis (49 matched patients): Y ~ patient + tissue; sign-flip test.
  Feature level (predefined scope: the 224 miRNAs only): OLS F-tests, BH-FDR.
"""

import os
import platform
import sys

import numpy as np
import pandas as pd
from scipy import stats

NORM = os.path.join("data", "normalized")
AUDIT = os.path.join("data", "audit")
OUT = os.path.join("data", "qc_plate_audit")
os.makedirs(OUT, exist_ok=True)
SEED = 20261024
N_PERM = 999
N_TOP_GENES = 2000

_log = None


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t)
    if _log:
        _log.write(t + "\n")


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


# ================================================================== helpers
def dummies(*factors):
    """Design matrix: intercept + treatment-coded dummies for each factor."""
    if not factors:
        return None  # intercept-only model (Y is always centered)
    cols = [np.ones(len(factors[0]))]
    for f in factors:
        d = pd.get_dummies(pd.Series(np.asarray(f)), drop_first=True, dtype=float)
        cols.extend(d.to_numpy().T)
    return np.column_stack(cols)


def fitted_ss(Y, X):
    """Sum of squares explained by design X beyond the intercept (Y already centered)."""
    if X is None:
        return 0.0, 1
    q, _ = np.linalg.qr(X)
    proj = q.T @ Y
    return float(np.sum(proj ** 2)), np.linalg.matrix_rank(X)


def partition(Y, reduced, full):
    """SS of the extra term(s) in `full` beyond `reduced`, and pseudo-F."""
    ss_r, df_r = fitted_ss(Y, reduced)
    ss_f, df_f = fitted_ss(Y, full)
    ss_tot = float(np.sum(Y ** 2))
    extra, df_extra = ss_f - ss_r, df_f - df_r
    df_res = Y.shape[0] - df_f
    f = (extra / df_extra) / ((ss_tot - ss_f) / df_res) if df_extra > 0 else np.nan
    return {"ss_extra": extra, "df_extra": df_extra, "R2_of_total": extra / ss_tot,
            "partial_R2": extra / (ss_tot - ss_r), "pseudoF": f, "ss_total": ss_tot}


def restricted_perm(labels, strata, rng):
    labels = np.asarray(labels).copy()
    strata = np.asarray(strata)
    for s in np.unique(strata):
        idx = np.where(strata == s)[0]
        labels[idx] = labels[rng.permutation(idx)]
    return labels


def perm_test(Y, make_reduced, make_full, term, others, strata, rng, n=N_PERM):
    """Permutation p-value for `term` given `others`, permuting term within strata."""
    obs = partition(Y, make_reduced(others), make_full(term, others))
    count, null_r2 = 0, []
    for _ in range(n):
        t = restricted_perm(term, strata, rng)
        r = partition(Y, make_reduced(others), make_full(t, others))
        null_r2.append(r["R2_of_total"])
        if r["pseudoF"] >= obs["pseudoF"] - 1e-12:
            count += 1
    obs["p_perm"] = (count + 1) / (n + 1)
    obs["null_R2_mean"] = float(np.mean(null_r2))
    obs["null_R2_95pct"] = float(np.percentile(null_r2, 95))
    obs["excess_R2"] = obs["R2_of_total"] - obs["null_R2_mean"]
    return obs


def plate_jackknife_ci(fn, est, plate):
    """Leave-one-plate-out (cluster) jackknife 95% interval for a statistic fn(idx).
    Resampling individual samples with replacement was rejected: duplicated samples
    fit many-level factors perfectly and bias R2 upward."""
    plate = np.asarray(plate)
    vals = np.array([fn(np.where(plate != g)[0]) for g in np.unique(plate)])
    g = len(vals)
    se = np.sqrt((g - 1) / g * np.sum((vals - vals.mean()) ** 2))
    return est - 1.96 * se, est + 1.96 * se


def cramers_v(ct):
    chi2 = stats.chi2_contingency(ct, correction=False)[0]
    n = ct.to_numpy().sum()
    r, k = ct.shape
    phi2 = chi2 / n
    phi2c = max(0, phi2 - (k - 1) * (r - 1) / (n - 1))
    rc, kc = r - (r - 1) ** 2 / (n - 1), k - (k - 1) ** 2 / (n - 1)
    return np.sqrt(phi2c / max(1e-12, min(kc - 1, rc - 1))), chi2


def chi2_perm_p(a, b, rng, n=9999):
    ct = pd.crosstab(a, b)
    obs = stats.chi2_contingency(ct, correction=False)[0]
    a = np.asarray(a)
    hits = sum(stats.chi2_contingency(pd.crosstab(rng.permutation(a), b), correction=False)[0] >= obs - 1e-9
               for _ in range(n))
    return (hits + 1) / (n + 1)


def pca(Y, n=10):
    u, s, _ = np.linalg.svd(Y, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2) * 100
    return u[:, :n] * s[:n], var[:n]


def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out


# ================================================================== part 1
def part1():
    header("PART 1. SAMPLE METADATA AUDIT")
    s = pd.read_csv(os.path.join(NORM, "tcga_samples.csv"))
    tmm = pd.read_csv(os.path.join(NORM, "tcga_tmm_factors.csv")).set_index("sample")
    ali = pd.read_csv(os.path.join(AUDIT, "tcga_aliquots.csv")).set_index("sample")
    mi = pd.read_parquet(os.path.join(NORM, "tcga_mirna_log2tmmcpm.parquet"))
    mr = pd.read_parquet(os.path.join(NORM, "tcga_mrna_log2tmmcpm.parquet"))

    say("  Metadata columns available:")
    say("    tissue: tcga_samples.csv 'tissue' | patient: 'patient' | library size: 'mirna_library',"
        " 'mrna_library' (+ TMM effective libraries in tcga_tmm_factors.csv)")
    say("    QC flags: 'mirna_qc_flag', 'mrna_qc_flag' | sequencing plate: NOT a stored column;"
        " derived from aliquot barcode field 6 (tcga_aliquots.csv)")
    say("    source site: NOT a stored column; derived from sample barcode field 2 (TCGA tissue source site code)")
    say("    Not available in local files: sequencing date/center run IDs, RNA quality (RIN),")
    say("    tumor purity, clinical covariates (stage, etiology). These would need a separate download.")

    meta = pd.DataFrame({
        "sample": s["sample"], "patient": s["patient"], "tissue": s["tissue"],
        "site": s["sample"].str.split("-").str[1],
        "mirna_plate": ali.loc[s["sample"], "mirna_aliquot"].str.split("-").str[5].values,
        "mrna_plate": ali.loc[s["sample"], "mrna_aliquot"].str.split("-").str[5].values,
        "mirna_library": s["mirna_library"], "mrna_library": s["mrna_library"],
        "mirna_tmm_factor": tmm.loc[s["sample"], "mirna_tmm_factor"].values,
        "mrna_tmm_factor": tmm.loc[s["sample"], "mrna_tmm_factor"].values,
        "mirna_qc_flag": s["mirna_qc_flag"], "mrna_qc_flag": s["mrna_qc_flag"],
    })
    both = set(meta.loc[meta.tissue == "tumor", "patient"]) & set(meta.loc[meta.tissue == "normal", "patient"])
    meta["matched_pair"] = meta["patient"].isin(both)

    checks = pd.DataFrame([
        {"check": "sample IDs unique in metadata", "result": meta["sample"].is_unique},
        {"check": "metadata samples == miRNA TMM matrix columns (same order)", "result": list(mi.columns) == list(meta["sample"])},
        {"check": "metadata samples == mRNA TMM matrix columns (same order)", "result": list(mr.columns) == list(meta["sample"])},
        {"check": "every sample has a miRNA plate", "result": meta["mirna_plate"].notna().all()},
        {"check": "every sample has an mRNA plate", "result": meta["mrna_plate"].notna().all()},
        {"check": "miRNA plate <-> mRNA plate is one-to-one",
         "result": bool(meta.groupby("mirna_plate")["mrna_plate"].nunique().max() == 1
                        and meta.groupby("mrna_plate")["mirna_plate"].nunique().max() == 1)},
        {"check": "aliquot sample matches sample ID",
         "result": bool((ali.loc[meta["sample"], "mirna_aliquot"].str[:16].values == meta["sample"].values).all())},
    ])
    for _, r in checks.iterrows():
        say(f"  [{'OK' if r['result'] else 'FAIL'}] {r['check']}")
    assert checks["result"].all(), "metadata checks failed"
    checks.to_csv(os.path.join(OUT, "id_checks.csv"), index=False)
    meta.to_csv(os.path.join(OUT, "sample_metadata.csv"), index=False)

    # counts
    pt = pd.crosstab(meta["mirna_plate"], meta["tissue"]).reindex(columns=["tumor", "normal"], fill_value=0)
    pt["mrna_plate"] = meta.groupby("mirna_plate")["mrna_plate"].first()
    pt["class"] = np.select([pt["normal"].eq(0), pt["tumor"].eq(0)], ["tumor only", "normal only"], "both")
    pt = pt.sort_values(["class", "normal", "tumor"], ascending=[True, False, False])
    pt.index.name = "mirna_plate"
    pt.to_csv(os.path.join(OUT, "plate_tissue_counts.csv"))
    st = pd.crosstab(meta["site"], meta["tissue"]).reindex(columns=["tumor", "normal"], fill_value=0)
    st["class"] = np.select([st["normal"].eq(0), st["tumor"].eq(0)], ["tumor only", "normal only"], "both")
    st = st.sort_values(["normal", "tumor"], ascending=False)
    st.to_csv(os.path.join(OUT, "site_tissue_counts.csv"))

    say("\n  Plates (miRNA plate ID; the mRNA plate pairs one-to-one):")
    for cls, g in pt.groupby("class"):
        say(f"    {cls}: {len(g)} plates, {int(g['tumor'].sum())} tumors, {int(g['normal'].sum())} normals")
    say("    plates with normals: " + ", ".join(f"{i} ({r.normal}N/{r.tumor}T)" for i, r in pt[pt.normal > 0].iterrows()))
    say(f"\n  Sites: {len(st)}; with normals: {int((st.normal > 0).sum())}: " +
        ", ".join(f"{i} ({r.normal}N/{r.tumor}T)" for i, r in st[st.normal > 0].iterrows()))

    m = meta[meta.matched_pair].pivot(index="patient", columns="tissue", values="mirna_plate")
    same = int((m["tumor"] == m["normal"]).sum())
    say(f"\n  Matched patients: {len(m)}; tumor and normal on the SAME plate: {same}; different: {len(m) - same}")
    unmatched_normal = meta[(meta.tissue == "normal") & ~meta.matched_pair]
    say(f"  Normal samples without a matched tumor: {len(unmatched_normal)} "
        f"({', '.join(unmatched_normal['sample'])})")

    rng = np.random.default_rng(SEED)
    rows = []
    for factor in ["mirna_plate", "site"]:
        ct = pd.crosstab(meta["tissue"], meta[factor])
        v, chi2 = cramers_v(ct)
        p = chi2_perm_p(meta["tissue"].values, meta[factor].values, rng)
        mixed = ct.loc[:, (ct > 0).all(axis=0)]
        frac_norm_mixed = mixed.loc["normal"].sum() / ct.loc["normal"].sum()
        rows.append({"factor": factor, "levels": ct.shape[1], "cramers_V_bias_corrected": v, "chi2": chi2,
                     "p_permutation": p, "levels_with_both_tissues": mixed.shape[1],
                     "share_of_normals_on_mixed_levels": frac_norm_mixed,
                     "share_of_tumors_on_mixed_levels": mixed.loc["tumor"].sum() / ct.loc["tumor"].sum()})
        say(f"\n  tissue ~ {factor}: Cramer's V = {v:.2f} (bias-corrected), chi2 = {chi2:.1f}, "
            f"permutation p = {p:.4f}")
        say(f"    levels with both tissues: {mixed.shape[1]} of {ct.shape[1]}; "
            f"normals on such levels: {frac_norm_mixed:.0%}; tumors on such levels: "
            f"{rows[-1]['share_of_tumors_on_mixed_levels']:.0%}")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "tissue_association.csv"), index=False)
    say("\n  Interpretation: the design is IMBALANCED (normals concentrated on a minority of plates),")
    say("  not COMPLETELY confounded (complete confounding = no plate holding both tissues).")
    return meta, mi, mr, pt, st


# ================================================================== part 2
def part2(meta, Ymi, Ymr, pt, st):
    header("PART 2. VISUAL QC")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False})
    T_COL, N_COL = "#d98a5f", "#1f3a93"
    plates = list(pt.index)
    cmap = plt.get_cmap("tab20")
    plate_col = {p: cmap(i % 20) for i, p in enumerate(plates)}
    saved = []

    def save(fig, name):
        p = os.path.join(OUT, name)
        fig.savefig(p, dpi=200, bbox_inches="tight")
        plt.close(fig)
        saved.append(p)

    # counts by plate
    fig, ax = plt.subplots(figsize=(10, 4))
    x = np.arange(len(pt))
    ax.bar(x, pt["tumor"], color=T_COL, label="tumor")
    ax.bar(x, pt["normal"], bottom=pt["tumor"], color=N_COL, label="normal")
    ax.set_xticks(x, [f"{i}\n{pt.loc[i, 'mrna_plate']}" for i in pt.index], rotation=0, fontsize=7)
    ax.set_xlabel("Sequencing plate (top: miRNA plate ID, bottom: paired mRNA plate ID)")
    ax.set_ylabel("Samples")
    ax.set_title("Samples per sequencing plate, by tissue (TCGA-LIHC, n = 417)")
    for xi, (_, r) in zip(x, pt.iterrows()):
        if r["normal"]:
            ax.text(xi, r["tumor"] + r["normal"] + 0.6, f"{int(r['normal'])}N", ha="center", fontsize=7, color=N_COL)
    ax.legend(frameon=False)
    save(fig, "counts_by_plate.png")

    # counts by site
    fig, ax = plt.subplots(figsize=(12, 4))
    x = np.arange(len(st))
    ax.bar(x, st["tumor"], color=T_COL, label="tumor")
    ax.bar(x, st["normal"], bottom=st["tumor"], color=N_COL, label="normal")
    ax.set_xticks(x, st.index, rotation=90, fontsize=7)
    ax.set_xlabel("Tissue source site (TCGA barcode code)")
    ax.set_ylabel("Samples")
    ax.set_title("Samples per tissue source site, by tissue")
    ax.legend(frameon=False)
    save(fig, "counts_by_site.png")

    def scatter(ax, sc, var, groups, colors, title, legend_title):
        for g in colors:
            m = np.asarray(groups) == g
            if m.any():
                ax.scatter(sc[m, 0], sc[m, 1], s=14, alpha=.8, color=colors[g], label=str(g), edgecolors="none")
        ax.set_xlabel(f"PC1 ({var[0]:.1f}% of variance)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}% of variance)")
        ax.set_title(title, fontsize=10)
        ax.legend(title=legend_title, fontsize=6.5, title_fontsize=7, frameon=False,
                  bbox_to_anchor=(1.01, 1), loc="upper left", ncol=1 if len(colors) < 12 else 2)

    tissue = meta["tissue"].values
    plate = meta["mirna_plate"].values
    for lab, Y in [("miRNA", Ymi), ("mRNA", Ymr)]:
        tag = lab.lower()
        sc, var = pca(Y)
        for kind, groups, colors, lt in [("tissue", tissue, {"tumor": T_COL, "normal": N_COL}, "tissue"),
                                         ("plate", plate, plate_col, "plate (miRNA ID)")]:
            fig, ax = plt.subplots(figsize=(7.2, 5))
            scatter(ax, sc, var, groups, colors, f"{lab} PCA (TMM log2-CPM), colored by {kind}", lt)
            save(fig, f"pca_{tag}_by_{kind}.png")
        for t in ["tumor", "normal"]:
            m = tissue == t
            Ys = Y[m] - Y[m].mean(axis=0)
            sc_t, var_t = pca(Ys)
            fig, ax = plt.subplots(figsize=(7.2, 5))
            scatter(ax, sc_t, var_t, plate[m], {p: plate_col[p] for p in plates if p in set(plate[m])},
                    f"{lab} PCA within {t}s only (n = {m.sum()}), colored by plate", "plate (miRNA ID)")
            save(fig, f"pca_{tag}_{t}s_by_plate.png")
    for p in saved:
        say(f"  saved {p}")


# ================================================================== part 3
def part3(meta, Ymi, Ymr, features_mi):
    header("PART 3. QUANTIFYING TECHNICAL EFFECTS")
    rng = np.random.default_rng(SEED)
    tissue = meta["tissue"].values
    plate = meta["mirna_plate"].values
    site = meta["site"].values

    def X(*fs):
        return dummies(*fs)

    rows = []
    for lab, Y0 in [("miRNA", Ymi), ("mRNA", Ymr)]:
        Y = Y0 - Y0.mean(axis=0)
        say(f"\n  {lab} ({Y.shape[1]} features, {Y.shape[0]} samples)")
        tests = [
            ("tissue (alone)", lambda o: X(), lambda t, o: X(t), tissue, None, np.zeros(len(tissue))),
            ("plate (alone)", lambda o: X(), lambda t, o: X(t), plate, None, np.zeros(len(tissue))),
            ("site (alone)", lambda o: X(), lambda t, o: X(t), site, None, np.zeros(len(tissue))),
            ("plate | tissue", lambda o: X(o), lambda t, o: X(o, t), plate, tissue, tissue),
            ("tissue | plate", lambda o: X(o), lambda t, o: X(o, t), tissue, plate, plate),
            ("site | tissue", lambda o: X(o), lambda t, o: X(o, t), site, tissue, tissue),
            ("tissue | plate + site", lambda o: X(*o), lambda t, o: X(*o, t), tissue, (plate, site), plate),
        ]
        for name, red, full, term, others, strata in tests:
            r = perm_test(Y, red, full, term, others, strata, rng)
            if name in ("plate | tissue", "tissue | plate"):
                def fn(idx, term=term, others=others):
                    return partition(Y[idx] - Y[idx].mean(0), X(others[idx]), X(others[idx], term[idx]))["R2_of_total"]
                lo, hi = plate_jackknife_ci(fn, r["R2_of_total"], plate)
            else:
                lo, hi = np.nan, np.nan
            rows.append({"assay": lab, "subset": "all samples", "effect": name, "df": r["df_extra"],
                         "R2_of_total_variance": r["R2_of_total"], "partial_R2": r["partial_R2"],
                         "R2_ci95_low": lo, "R2_ci95_high": hi, "null_R2_mean": r["null_R2_mean"],
                         "excess_R2_over_null": r["excess_R2"], "pseudoF": r["pseudoF"], "p_perm": r["p_perm"]})
            ci = f" [95% plate-jackknife {lo:.3f}-{hi:.3f}]" if np.isfinite(lo) else ""
            say(f"    {name:<24} df={r['df_extra']:>3}  R2={r['R2_of_total']:.3f}{ci}  "
                f"null R2={r['null_R2_mean']:.3f}  excess={r['excess_R2']:.3f}  F={r['pseudoF']:.2f}  p={r['p_perm']:.3f}")

        # within tumors (pilot population) and within normals
        for sub in ["tumor", "normal"]:
            m = tissue == sub
            Ys = Y0[m] - Y0[m].mean(axis=0)
            for name, term in [("plate", plate[m]), ("site", site[m])]:
                r = perm_test(Ys, lambda o: X(), lambda t, o: X(t), term, None, np.zeros(m.sum()), rng)
                rows.append({"assay": lab, "subset": f"{sub}s only", "effect": name, "df": r["df_extra"],
                             "R2_of_total_variance": r["R2_of_total"], "partial_R2": r["partial_R2"],
                             "R2_ci95_low": np.nan, "R2_ci95_high": np.nan, "null_R2_mean": r["null_R2_mean"],
                             "excess_R2_over_null": r["excess_R2"], "pseudoF": r["pseudoF"], "p_perm": r["p_perm"]})
                adj = 1 - (1 - r["R2_of_total"]) * (m.sum() - 1) / (m.sum() - r["df_extra"] - 1)
                say(f"    {sub}s only: {name:<6} df={r['df_extra']:>3}  R2={r['R2_of_total']:.3f} "
                    f"(adjusted {adj:.3f}; null {r['null_R2_mean']:.3f})  F={r['pseudoF']:.2f}  p={r['p_perm']:.3f}")

        # plate x tissue interaction on mixed plates
        mixed = pd.crosstab(plate, tissue)
        mixed = mixed.index[(mixed > 0).all(axis=1)]
        mm = np.isin(plate, mixed)
        Ym = Y0[mm] - Y0[mm].mean(0)
        inter = pd.Series(plate[mm]).astype(str) + ":" + pd.Series(tissue[mm]).astype(str)
        r = partition(Ym, X(tissue[mm], plate[mm]), X(tissue[mm], plate[mm], inter.values))
        cnt = 0
        for _ in range(N_PERM):
            tp = restricted_perm(tissue[mm], plate[mm], rng)
            i2 = pd.Series(plate[mm]).astype(str) + ":" + pd.Series(tp).astype(str)
            if partition(Ym, X(tp, plate[mm]), X(tp, plate[mm], i2.values))["pseudoF"] >= r["pseudoF"] - 1e-12:
                cnt += 1
        p = (cnt + 1) / (N_PERM + 1)
        rows.append({"assay": lab, "subset": f"mixed plates only (n={mm.sum()})", "effect": "plate x tissue interaction",
                     "df": r["df_extra"], "R2_of_total_variance": r["R2_of_total"], "partial_R2": r["partial_R2"],
                     "R2_ci95_low": np.nan, "R2_ci95_high": np.nan, "pseudoF": r["pseudoF"], "p_perm": p})
        say(f"    mixed plates only (n={mm.sum()}): plate x tissue interaction df={r['df_extra']}  "
            f"R2={r['R2_of_total']:.3f}  F={r['pseudoF']:.2f}  p={p:.3f}")

        # paired: 49 matched patients
        mp = meta["matched_pair"].values
        Yp = Y0[mp] - Y0[mp].mean(0)
        pat, tis = meta.loc[mp, "patient"].values, tissue[mp]
        r = partition(Yp, X(pat), X(pat, tis))
        piv = pd.DataFrame(Y0[mp], index=pd.MultiIndex.from_arrays([pat, tis]))
        D = (piv.xs("tumor", level=1) - piv.xs("normal", level=1).loc[piv.xs("tumor", level=1).index]).to_numpy()
        obs = np.sum(D.mean(0) ** 2)
        cnt = sum(np.sum((D * rng.choice([-1, 1], size=(D.shape[0], 1))).mean(0) ** 2) >= obs - 1e-12
                  for _ in range(N_PERM))
        p = (cnt + 1) / (N_PERM + 1)
        rows.append({"assay": lab, "subset": "49 matched pairs", "effect": "tissue | patient",
                     "df": r["df_extra"], "R2_of_total_variance": r["R2_of_total"], "partial_R2": r["partial_R2"],
                     "R2_ci95_low": np.nan, "R2_ci95_high": np.nan, "pseudoF": r["pseudoF"], "p_perm": p})
        say(f"    49 matched pairs: tissue | patient  R2={r['R2_of_total']:.3f}  partial R2={r['partial_R2']:.3f}  "
            f"sign-flip p={p:.3f}  (plate is constant within 48/49 pairs, so it cancels)")

    mv = pd.DataFrame(rows)
    mv.to_csv(os.path.join(OUT, "multivariate_variance_partition.csv"), index=False)

    # ---------------- feature level (predefined: 224 miRNAs)
    say("\n  Feature level (predefined scope: the 224 CPM>=10 miRNAs; BH-FDR within each test family)")
    names = features_mi
    Yf = Ymi
    Xt, Xtp, Xp = X(tissue), X(tissue, plate), X(plate)
    n = len(tissue)
    tum = tissue == "tumor"
    Xpt = X(plate[tum])
    ti = list(pd.get_dummies(pd.Series(tissue), drop_first=True).columns)[0]
    res = []
    for j, mname in enumerate(names):
        y = Yf[:, j]

        def rss(Xm, yy=y):
            b, *_ = np.linalg.lstsq(Xm, yy, rcond=None)
            e = yy - Xm @ b
            return e @ e, b

        rss_t, b_t = rss(Xt)
        rss_tp, b_tp = rss(Xtp)
        rss_p, _ = rss(Xp)
        rss_0 = np.sum((y - y.mean()) ** 2)
        df_tp = n - np.linalg.matrix_rank(Xtp)
        k_p = np.linalg.matrix_rank(Xtp) - np.linalg.matrix_rank(Xt)
        F_p = ((rss_t - rss_tp) / k_p) / (rss_tp / df_tp)
        F_t = ((rss_p - rss_tp) / 1) / (rss_tp / df_tp)
        sigma2 = rss_tp / df_tp
        cov = sigma2 * np.linalg.pinv(Xtp.T @ Xtp)
        sign = 1 if ti == "tumor" else -1
        yt = y[tum]
        rss_t0 = np.sum((yt - yt.mean()) ** 2)
        rss_tpl, _ = rss(Xpt, yt)
        k_pt = np.linalg.matrix_rank(Xpt) - 1
        df_pt = tum.sum() - np.linalg.matrix_rank(Xpt)
        F_pt = ((rss_t0 - rss_tpl) / k_pt) / (rss_tpl / df_pt)
        res.append({
            "mimat": mname,
            "tumor_minus_normal_unadjusted": sign * b_t[1],
            "tumor_minus_normal_plate_adjusted": sign * b_tp[1],
            "se_plate_adjusted": np.sqrt(cov[1, 1]),
            "p_tissue_given_plate": stats.f.sf(F_t, 1, df_tp),
            "partial_R2_plate_given_tissue": (rss_t - rss_tp) / rss_t,
            "p_plate_given_tissue": stats.f.sf(F_p, k_p, df_tp),
            "R2_plate_in_tumors": 1 - rss_tpl / rss_t0,
            "p_plate_in_tumors": stats.f.sf(F_pt, k_pt, df_pt),
        })
    fl = pd.DataFrame(res)
    for c in ["p_tissue_given_plate", "p_plate_given_tissue", "p_plate_in_tumors"]:
        fl[c.replace("p_", "q_")] = bh(fl[c])
    fl["ci95_low_adjusted"] = fl["tumor_minus_normal_plate_adjusted"] - 1.96 * fl["se_plate_adjusted"]
    fl["ci95_high_adjusted"] = fl["tumor_minus_normal_plate_adjusted"] + 1.96 * fl["se_plate_adjusted"]
    fl.to_csv(os.path.join(OUT, "feature_level_mirna.csv"), index=False)

    # paired fold changes for comparison
    mp = meta["matched_pair"].values
    piv = pd.DataFrame(Ymi[mp], index=pd.MultiIndex.from_arrays([meta.loc[mp, "patient"], tissue[mp]]), columns=names)
    paired_fc = (piv.xs("tumor", level=1) - piv.xs("normal", level=1).loc[piv.xs("tumor", level=1).index]).mean()
    fl["tumor_minus_normal_paired"] = paired_fc.reindex(fl["mimat"]).values

    # sensitivity: plates holding both tissues only
    ctp = pd.crosstab(plate, tissue)
    mixed = ctp.index[(ctp > 0).all(axis=1)]
    mm = np.isin(plate, mixed)
    Xm = X(tissue[mm], plate[mm])
    dfm = mm.sum() - np.linalg.matrix_rank(Xm)
    covm = np.linalg.pinv(Xm.T @ Xm)
    sens = []
    for j in range(len(names)):
        y = Ymi[mm, j]
        b, *_ = np.linalg.lstsq(Xm, y, rcond=None)
        e = y - Xm @ b
        se = np.sqrt(e @ e / dfm * covm[1, 1])
        tt = b[1] / se
        sens.append((sign * b[1], se, 2 * stats.t.sf(abs(tt), dfm)))
    sens = np.array(sens)
    fl["tumor_minus_normal_mixed_plates"] = sens[:, 0]
    fl["se_mixed_plates"] = sens[:, 1]
    fl["q_tissue_mixed_plates"] = bh(sens[:, 2])
    say(f"    sensitivity on mixed plates: n = {mm.sum()} ({int((tissue[mm]=='tumor').sum())} T / "
        f"{int((tissue[mm]=='normal').sum())} N) on {len(mixed)} plates")
    u, a, pfc = fl["tumor_minus_normal_unadjusted"], fl["tumor_minus_normal_plate_adjusted"], fl["tumor_minus_normal_paired"]
    summ = {
        "miRNAs tested": len(fl),
        "plate | tissue: q<0.05": int((fl["q_plate_given_tissue"] < 0.05).sum()),
        "plate | tissue: median partial R2": fl["partial_R2_plate_given_tissue"].median(),
        "plate within tumors: q<0.05": int((fl["q_plate_in_tumors"] < 0.05).sum()),
        "plate within tumors: median R2": fl["R2_plate_in_tumors"].median(),
        "tissue | plate: q<0.05": int((fl["q_tissue_given_plate"] < 0.05).sum()),
        "tissue effect: corr(unadjusted, plate-adjusted)": np.corrcoef(u, a)[0, 1],
        "tissue effect: median |adjusted - unadjusted| (log2)": float(np.median(np.abs(a - u))),
        "tissue effect: sign changes after plate adjustment": int((np.sign(u) != np.sign(a)).sum()),
        "tissue effect: corr(plate-adjusted, paired 49 patients)": np.corrcoef(a, pfc)[0, 1],
        "tissue effect: median SE inflation from plate adjustment": None,
        "mixed-plate sensitivity: n samples": int(mm.sum()),
        "mixed-plate sensitivity: corr with full plate-adjusted": np.corrcoef(a, fl["tumor_minus_normal_mixed_plates"])[0, 1],
        "mixed-plate sensitivity: q<0.05": int((fl["q_tissue_mixed_plates"] < 0.05).sum()),
        "mixed-plate sensitivity: median SE ratio vs full adjusted": float(np.median(fl["se_mixed_plates"] / fl["se_plate_adjusted"])),
    }
    se_un = []
    for j in range(len(names)):
        y = Ymi[:, j]
        b, *_ = np.linalg.lstsq(Xt, y, rcond=None)
        e = y - Xt @ b
        s2 = e @ e / (n - 2)
        se_un.append(np.sqrt(s2 * np.linalg.inv(Xt.T @ Xt)[1, 1]))
    summ["tissue effect: median SE inflation from plate adjustment"] = float(np.median(fl["se_plate_adjusted"] / np.array(se_un)))
    for k, v in summ.items():
        say(f"    {k}: {v:.3f}" if isinstance(v, float) else f"    {k}: {v}")
    pd.DataFrame(list(summ.items()), columns=["metric", "value"]).to_csv(
        os.path.join(OUT, "feature_level_summary.csv"), index=False)
    fl.to_csv(os.path.join(OUT, "feature_level_mirna.csv"), index=False)

    # library size / TMM factor vs plate and tissue (technical covariates)
    say("\n  Technical covariates (log library size, log TMM factor) explained by tissue and plate:")
    tc = []
    for c in ["mirna_library", "mrna_library", "mirna_tmm_factor", "mrna_tmm_factor"]:
        y = np.log2(meta[c].values)
        y = (y - y.mean())[:, None]
        r1 = partition(y, X(), X(tissue))
        r2 = partition(y, X(tissue), X(tissue, plate))
        tc.append({"covariate": c, "R2_tissue": r1["R2_of_total"], "partial_R2_plate_given_tissue": r2["partial_R2"],
                   "F_plate_given_tissue": r2["pseudoF"],
                   "p_plate_given_tissue": stats.f.sf(r2["pseudoF"], r2["df_extra"], len(y) - np.linalg.matrix_rank(X(tissue, plate)))})
        say(f"    {c:<18} R2 tissue={r1['R2_of_total']:.3f}  partial R2 plate|tissue={r2['partial_R2']:.3f}  "
            f"p={tc[-1]['p_plate_given_tissue']:.2g}")
    pd.DataFrame(tc).to_csv(os.path.join(OUT, "technical_covariates.csv"), index=False)
    return mv, fl, summ


def main():
    global _log
    _log = open(os.path.join(OUT, "run_log.txt"), "w", encoding="utf-8")
    meta, mi, mr, pt, st = part1()
    feats = pd.read_csv(os.path.join(NORM, "tcga_mirna_features.csv"), index_col="mimat")
    mi10 = [m for m in feats.index[feats["pass_cpm10"]] if m in mi.index]
    Ymi = mi.loc[mi10].to_numpy(float).T
    top = mr.var(axis=1).sort_values(ascending=False, kind="mergesort").index[:N_TOP_GENES]
    Ymr = mr.loc[top].to_numpy(float).T
    say(f"\n  Representations: miRNA {Ymi.shape[1]} features; mRNA {Ymr.shape[1]} most variable genes")
    part2(meta, Ymi - Ymi.mean(0), Ymr - Ymr.mean(0), pt, st)
    part3(meta, Ymi, Ymr, mi10)
    import matplotlib
    vers = {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
            "pandas": pd.__version__, "scipy": __import__("scipy").__version__, "matplotlib": matplotlib.__version__,
            "seed": SEED, "permutations": N_PERM}
    with open(os.path.join(OUT, "versions.txt"), "w") as f:
        for k, v in vers.items():
            f.write(f"{k}: {v}\n")
    say("\nDone. Outputs in " + OUT)
    _log.close()


if __name__ == "__main__":
    main()

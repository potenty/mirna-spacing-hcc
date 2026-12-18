"""Check 1 (before v3.2): does the SPw_st standard error account for dependence between triplets?

Uses the observed DiD vectors saved by the v3.1 audit (sim8): 100 independent datasets per scenario, no permutations.
Under N0 the spread of a statistic ACROSS independent datasets is its true sampling SD, so it can be compared with the
average standard error the formula reports inside each dataset.

Two standard errors are compared:
  SE_within : the audit's formula (pooled within-cell variance, triplets treated as independent)
  SE_between: between-gene, sd(gene contrasts)/sqrt(G), each gene contrast treated as one unit (within-gene
              dependence absorbed; cross-gene dependence through shared miRNAs is not)
"""
import os, sys
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "data", "pilot_v31_audit", "code"))
os.chdir(ROOT)
import pilot_v31_engine as V
import sim8_audit as S
E = V.E
OUT = os.path.join("data", "pilot_v32_checks")
d = E.load(); st = V.build(d)
sites = pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet"))
st.spacing(sites)
ns = sites.groupby(["mimat", "gene_id"]).size().to_dict()
Tt = st.T.loc[st.trip_idx]
sbin = np.minimum(np.array([ns[(a, g)] for a, g in zip(Tt.mirna_a, Tt.gene_id)])
                  + np.array([ns[(b, g)] for b, g in zip(Tt.mirna_b, Tt.gene_id)]), 4)
cells = S.label_groups(st, sbin)
genes = sorted({gi for gi, _, _ in cells}); G = len(genes)
sym = {gi: d["gfeat"].loc[st.trip_gene[c[0]], "gene_name"] for gi, c, _ in cells}


def parts(v):
    """gene contrasts and their within-cell formula variances (same weights as SPw_st)."""
    acc = {}
    for gi, c, f in cells:
        x = v[np.concatenate([c, f])]
        acc.setdefault(gi, []).append((len(c), v[c].mean() - v[f].mean(), x.var(ddof=1) * (1 / len(c) + 1 / len(f))))
    cg, vg = [], []
    for gi in genes:
        L = acc[gi]; W = sum(w for w, _, _ in L)
        cg.append(sum(w * x for w, x, _ in L) / W); vg.append(sum((w / W) ** 2 * vv for w, _, vv in L))
    return np.array(cg), np.array(vg)


runs = {}
for tag in ["n0b", "c1", "c2", "c3", "c4", "thrb"]:
    a = np.load(os.path.join("data", "pilot_v31_audit", "sim8", f"did_{tag}.npy"))
    sc = pd.read_csv(os.path.join("data", "pilot_v31_audit", "sim8", f"sim8_{tag}.csv")).scenario.to_numpy()
    for s in np.unique(sc):
        runs[s] = a[sc == s]

# ---- N0: true sampling variability vs formula ----
CG, VG = zip(*[parts(v) for v in runs["N0"]]); CG, VG = np.array(CG), np.array(VG)
num = CG.mean(axis=1)
sd_true = num.std(ddof=1)
se_w = np.sqrt(VG.sum(axis=1)) / G
se_b = CG.std(axis=1, ddof=1) / np.sqrt(G)
cov = np.cov(CG.T)
diag_share = np.trace(cov) / cov.sum()
gene_ratio = CG.var(axis=0, ddof=1) / VG.mean(axis=0)
lines = [
    f"N0, 100 independent datasets, {G} genes",
    f"true SD of the SPw_st numerator across datasets: {sd_true:.4f}",
    f"mean SE_within (audit formula):                  {se_w.mean():.4f}  -> true/formula = {sd_true / np.sqrt((se_w ** 2).mean()):.2f}",
    f"mean SE_between (gene-level):                    {se_b.mean():.4f}  -> true/formula = {sd_true / np.sqrt((se_b ** 2).mean()):.2f}",
    f"share of numerator variance from gene variances (diagonal): {diag_share:.2f}; from cross-gene covariance: {1 - diag_share:.2f}",
    f"mean cross-gene correlation of gene contrasts: {(cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov))))[np.triu_indices(G, 1)].mean():+.3f}",
    "per-gene ratio (true variance of gene contrast / formula variance): "
    f"median {np.median(gene_ratio):.2f}, range {gene_ratio.min():.2f}-{gene_ratio.max():.2f}",
]
gr = pd.DataFrame({"symbol": [sym[g] for g in genes], "n_close": [sum(len(c) for gi, c, _ in cells if gi == g) for g in genes],
                   "true_var_over_formula_var": gene_ratio.round(2)}).sort_values("n_close", ascending=False)
gr.to_csv(os.path.join(OUT, "gene_variance_ratio_N0.csv"), index=False)
lines.append("largest genes: " + "; ".join(f"{r.symbol} ({r.n_close} close) {r.true_var_over_formula_var}" for r in gr.head(5).itertuples()))

# ---- every scenario: how the two studentized statistics spread, relative to N0 ----
def tstats(v):
    cg, vg = parts(v)
    return cg.mean() / (np.sqrt(vg.sum()) / G), cg.mean() / (cg.std(ddof=1) / np.sqrt(G))
base = np.array([tstats(v) for v in runs["N0"]])
rows = []
for s, A in runs.items():
    t = np.array([tstats(v) for v in A])
    rows.append({"scenario": s,
                 "t_within mean shift (N0 SD)": round((t[:, 0].mean() - base[:, 0].mean()) / base[:, 0].std(ddof=1), 2),
                 "t_within spread vs N0": round(t[:, 0].std(ddof=1) / base[:, 0].std(ddof=1), 2),
                 "t_between mean shift (N0 SD)": round((t[:, 1].mean() - base[:, 1].mean()) / base[:, 1].std(ddof=1), 2),
                 "t_between spread vs N0": round(t[:, 1].std(ddof=1) / base[:, 1].std(ddof=1), 2)})
R = pd.DataFrame(rows).set_index("scenario"); R.to_csv(os.path.join(OUT, "studentization_spread.csv"))
lines.append(f"\nN0 spread of t_within across datasets: {base[:, 0].std(ddof=1):.2f} (1.00 would mean the formula SE is right)")
lines.append(f"N0 spread of t_between across datasets: {base[:, 1].std(ddof=1):.2f}")
txt = "\n".join(lines) + "\n\n" + R.to_string()
open(os.path.join(OUT, "dependence_check.txt"), "w").write(txt); print(txt)

"""Shared engine for pilot v2: candidate set, fast vectorised interaction fits, controls, and inference.

Fits for one miRNA pair share a design matrix, so all genes tested with that pair (real target(s) and
matched controls) are fitted with a single QR decomposition. HC3 variance for one coefficient:
Var(b_k) = sum_i A_ki^2 * (e_i / (1 - h_i))^2, with A = (X'X)^-1 X'.
"""
import os
import re
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats

NORM = os.path.join("data", "normalized")
MAP = os.path.join("data", "mapping")
TGT = os.path.join("data", "targets")
QC = os.path.join("data", "qc_plate_audit")

R_MAX = 0.80
N_CONTROLS = 5
STRONG = re.compile(r"reporter|western|immunoblot|qpcr|qrt-pcr|rt-qpcr|quantitative pcr", re.I)
# hepatic-tumour composition markers (sensitivity S1); fixed in advance, common textbook markers
MARKERS = {
    "immune": ["PTPRC", "CD3E", "CD68", "CD163", "LYZ"],
    "stromal": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "KDR"],
}


def zs(x, axis=0):
    x = np.asarray(x, float)
    return (x - x.mean(axis=axis, keepdims=True)) / x.std(axis=axis, ddof=1, keepdims=True)


def rin(x):
    x = np.asarray(x, float)
    r = stats.rankdata(x, axis=0)
    return stats.norm.ppf((r - 0.5) / x.shape[0])


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def load():
    meta = pd.read_csv(os.path.join(QC, "sample_metadata.csv"))
    tum = meta[meta["tissue"] == "tumor"].reset_index(drop=True)
    mi = pd.read_parquet(os.path.join(NORM, "tcga_mirna_log2tmmcpm.parquet"))[tum["sample"]]
    mr = pd.read_parquet(os.path.join(NORM, "tcga_mrna_log2tmmcpm.parquet"))[tum["sample"]]
    feats = pd.read_csv(os.path.join(NORM, "tcga_mirna_features.csv"), index_col="mimat")
    gfeat = pd.read_csv(os.path.join(NORM, "tcga_mrna_features.csv"), index_col="gene_id")
    pe = pd.read_csv(os.path.join(MAP, "probe_eligibility.csv"))
    ev = pd.read_parquet(os.path.join(TGT, "target_evidence.parquet"))
    mtb = pd.read_csv(os.path.join(TGT, "mirtarbase_human.csv"),
                      usecols=["mimat", "gene_id", "experiments", "support_type"])
    seq, name = {}, None
    with open(os.path.join(MAP, "mature.fa"), encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                name = p[1] if len(p) > 1 and p[1].startswith("MIMAT") else None
            elif name:
                seq[name] = line.strip().upper().replace("T", "U")
    return dict(tum=tum, mi=mi, mr=mr, feats=feats, gfeat=gfeat, pe=pe, ev=ev, mtb=mtb, seq=seq)


def tier_a_v2(ev, mtb):
    """Tier A v2: strong experiment AND functional support (excludes pairs whose only strong evidence is
    labelled Non-Functional, i.e. the experiment found no effect) AND a TargetScan site."""
    st = mtb["support_type"].astype(str)
    functional = st.str.contains("Functional MTI") & ~st.str.fullmatch(r"Non-Functional MTI.*")
    strong_fun = mtb[mtb["experiments"].astype(str).str.contains(STRONG) & functional]
    sf = set(zip(strong_fun.mimat, strong_fun.gene_id))
    ts = ev[ev["ts_sites"] > 0]
    keep = [(m, g) in sf for m, g in zip(ts.mimat, ts.gene_id)]
    return ts.loc[keep, ["mimat", "gene_id", "symbol"]].reset_index(drop=True)


def candidate_set(d, tier="A2", log=print):
    feats, pe, ev, mi, seq = d["feats"], d["pe"], d["ev"], d["mi"], d["seq"]
    elig = set(pe.loc[pe["primary_eligible"], "matched_mimat"])
    near_dup = set(feats.index[feats["shares_sequence_with"].fillna("") != ""])
    S = sorted((set(feats.index[feats["pass_cpm10"]]) & elig & set(mi.index)) - near_dup)
    if tier == "A2":
        A = tier_a_v2(ev, d["mtb"])
    elif tier == "A1":
        A = ev[ev["tier_A_validated_and_predicted"].fillna(False).astype(bool)][["mimat", "gene_id", "symbol"]]
    elif tier == "B":
        A = ev[ev["tier_B_conserved_prediction"].fillna(False).astype(bool)][["mimat", "gene_id", "symbol"]]
    A = A[A["mimat"].isin(S)].drop_duplicates(["mimat", "gene_id"]).reset_index(drop=True)
    tg = A.groupby("mimat")["gene_id"].apply(set)
    T = pd.DataFrame([(a, b, g) for a, b in combinations(sorted(tg.index), 2) for g in sorted(tg[a] & tg[b])],
                     columns=["mirna_a", "mirna_b", "gene_id"])
    n_all = len(T)
    seed = {m: seq.get(m, "")[1:8] for m in tg.index}
    T["same_seed"] = [seed[a] == seed[b] for a, b in zip(T.mirna_a, T.mirna_b)]
    C = mi.loc[sorted(tg.index)].T.corr()
    T["r_ab"] = [C.loc[a, b] for a, b in zip(T.mirna_a, T.mirna_b)]
    n_seed = int(T.same_seed.sum())
    T = T[~T.same_seed]
    n_r = int((T.r_ab.abs() > R_MAX).sum())
    T = T[T.r_ab.abs() <= R_MAX].drop(columns="same_seed").reset_index(drop=True)
    info = dict(universe=len(S), tierA_pairs=len(A), mirnas_with_targets=len(tg), triplets_all=n_all,
                excl_same_seed=n_seed, excl_r=n_r, triplets=len(T),
                pairs=T[["mirna_a", "mirna_b"]].drop_duplicates().shape[0], genes=T.gene_id.nunique(),
                mirnas=len(set(T.mirna_a) | set(T.mirna_b)))
    assert not T.duplicated(["mirna_a", "mirna_b", "gene_id"]).any()
    return T, A, S, info


def covariates(tum, extra=None):
    plate = pd.get_dummies(tum["mirna_plate"], drop_first=True, dtype=float).to_numpy()
    X = np.column_stack([np.ones(len(tum)), np.log2(tum["mirna_library"].to_numpy(float)),
                         np.log2(tum["mrna_library"].to_numpy(float)), plate])
    if extra is not None:
        X = np.column_stack([X, extra])
    keep = (np.ptp(X, axis=0) > 0) | (np.arange(X.shape[1]) == 0)
    return X[:, keep]


def matched_controls(genes, exclude_sets, mr, rng, n=N_CONTROLS):
    m, s = mr.mean(axis=1), mr.std(axis=1)
    cell = pd.qcut(m, 10, labels=False).astype(str) + "_" + pd.qcut(s, 10, labels=False).astype(str)
    pools = {c: np.array(list(idx)) for c, idx in cell.groupby(cell).groups.items()}
    out = []
    for g, ex in zip(genes, exclude_sets):
        pool = pools[cell[g]]
        pool = pool[[(x not in ex) and (x != g) for x in pool]]
        out.append(list(rng.choice(pool, size=min(n, len(pool)), replace=False)))
    return out


def build_jobs(T, anyt, mr, rng):
    """Per miRNA pair: real genes and their matched control genes.
    Controls are chosen ONCE PER TARGET GENE and reused for every triplet of that gene, so a target and its
    controls are tested against exactly the same set of miRNA pairs (needed for exchangeability). Controls
    exclude any-tier targets of every miRNA that appears in that gene's triplets."""
    mirs = pd.concat([T[["gene_id", "mirna_a"]].rename(columns={"mirna_a": "m"}),
                      T[["gene_id", "mirna_b"]].rename(columns={"mirna_b": "m"})]).groupby("gene_id")["m"].apply(set)
    genes = sorted(mirs.index)
    excl = [set().union(*[anyt.get(m, set()) for m in mirs[g]]) for g in genes]
    gene_ctrl = dict(zip(genes, matched_controls(genes, excl, mr, rng)))
    jobs = []
    for (a, b), grp in T.groupby(["mirna_a", "mirna_b"], sort=True):
        real = list(grp.gene_id)
        jobs.append((a, b, real, [gene_ctrl[g] for g in real], list(grp.index)))
    return jobs


def fit_pair(Y, za, zb, cov, quad=False):
    """Y: n x G (z-scored genes). Returns b_ab, se_ab (HC3), t, p for each column."""
    cols = [cov, za, zb]
    if quad:
        cols += [za ** 2, zb ** 2]
    cols.append(za * zb)
    X = np.column_stack(cols)
    q, r = np.linalg.qr(X)
    A = np.linalg.solve(r, q.T)
    ak = A[-1]
    beta = ak @ Y
    E = Y - q @ (q.T @ Y)
    h = np.sum(q ** 2, axis=1)
    W = (E / (1 - h)[:, None]) ** 2
    se = np.sqrt((ak ** 2) @ W)
    t = beta / se
    df = X.shape[0] - X.shape[1]
    return beta, se, t, 2 * stats.t.sf(np.abs(t), df)


def run_all(jobs, Zmi, Zmr, cov, quad=False, transform=None):
    """Zmi: dict mimat -> z vector; Zmr: DataFrame genes x samples (raw), z-scored inside.
    Returns real (aligned to T index) and control arrays."""
    real_rows, ctrl_rows = [], []
    for a, b, real, ctrls, idx in jobs:
        za, zb = Zmi[a], Zmi[b]
        genes = real + [c for cs in ctrls for c in cs]
        Y = Zmr.loc[genes].to_numpy(float).T
        if transform == "rin":
            Y, za, zb = rin(Y), rin(za[:, None])[:, 0], rin(zb[:, None])[:, 0]
        Y = zs(Y)
        za, zb = zs(za), zs(zb)
        bta, se, t, p = fit_pair(Y, za, zb, cov, quad)
        k = len(real)
        for j, ti in enumerate(idx):
            real_rows.append((ti, bta[j], se[j], t[j], p[j]))
        pos = k
        for j, (ti, cs) in enumerate(zip(idx, ctrls)):
            for _ in cs:
                ctrl_rows.append((ti, bta[pos], se[pos], t[pos], p[pos]))
                pos += 1
    R = pd.DataFrame(real_rows, columns=["t_idx", "b_ab", "se_ab", "t_ab", "p_ab"]).set_index("t_idx").sort_index()
    C = pd.DataFrame(ctrl_rows, columns=["t_idx", "b_ab", "se_ab", "t_ab", "p_ab"])
    return R, C


def enrichment_stat(R, C):
    cm = C.groupby("t_idx")["t_ab"].mean().reindex(R.index)
    return (R["t_ab"] - cm).to_numpy()


def cluster_boot_ci(d, clusters, rng, n=1000):
    cl = pd.Series(clusters).astype(str).to_numpy()
    u, inv = np.unique(cl, return_inverse=True)
    sums = np.bincount(inv, weights=d)
    cnts = np.bincount(inv)
    k = len(u)
    vals = np.empty(n)
    for i in range(n):
        pick = rng.integers(0, k, k)
        vals[i] = sums[pick].sum() / cnts[pick].sum()
    return np.percentile(vals, [2.5, 97.5])


def lam(p):
    p = np.clip(np.asarray(p, float), 1e-300, 1)
    return np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)


def plate_permutation(tum, rng):
    """Permutation of tumour sample order within plate (applied jointly to all mRNA genes)."""
    perm = np.arange(len(tum))
    for _, idx in tum.groupby("mirna_plate").groups.items():
        idx = np.array(list(idx))
        perm[idx] = rng.permutation(idx)
    return perm


def stack_with_controls(R, C, n_ctrl=N_CONTROLS):
    """Matrix (triplets x (1 + n_ctrl)) of t-values: column 0 = real target, others = matched controls.
    Triplets with fewer controls are padded with NaN."""
    Cg = C.groupby("t_idx")["t_ab"].apply(list).reindex(R.index)
    M = np.full((len(R), 1 + n_ctrl), np.nan)
    M[:, 0] = R["t_ab"].to_numpy()
    for i, v in enumerate(Cg):
        v = list(v)[:n_ctrl]
        M[i, 1:1 + len(v)] = v
    return M


def block_randomization_test(M, genes, rng, n=10000):
    """Exact-style randomization test of D = mean(real - mean(controls)).
    Under H0 the real target and its matched controls are exchangeable. Labels are re-drawn per REAL GENE
    (the same swap position for every triplet of that gene), which keeps the correlation among triplets that
    share a target gene (e.g. PTEN). Returns observed D, null draws, two-sided p."""
    cnt = np.sum(~np.isnan(M), axis=1)
    tot = np.nansum(M, axis=1)
    def D_of(newreal):
        return np.mean(newreal - (tot - newreal) / (cnt - 1))
    D_obs = D_of(M[:, 0])
    g = pd.Series(genes).astype(str).to_numpy()
    u, inv = np.unique(g, return_inverse=True)
    rows = np.arange(len(M))
    null = np.empty(n)
    for b in range(n):
        k = rng.integers(0, 1 + M.shape[1] - 1, size=len(u))[inv]
        k = np.where(k < cnt, k, 0)
        null[b] = D_of(M[rows, k])
    p = (1 + np.sum(np.abs(null - null.mean()) >= abs(D_obs - null.mean()))) / (1 + n)
    return D_obs, null, p

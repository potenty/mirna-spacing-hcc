"""Pilot v3 engine: double-controlled (difference-in-differences) contrast.

For each target gene g and each true co-targeting pair p = (a, b):
    DiD(g, p) = [t(g, p) - mean_k t(g, f_k)] - [mean_c t(c, p) - mean_{c,k} t(c, f_k)]
where c are g's matched control genes (fixed per gene, as in v2) and f_1..f_K are FAKE pairs matched to p
that do not target g or its controls. Anything specific to the gene cancels (it appears on both sides), and
anything specific to the pair cancels (it is applied to targets and controls). D3 = mean over triplets.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v2_engine as E  # noqa: E402  (shared loading, candidate set, controls, covariates, permutation)

K_FAKE = 3
DEGREE = 3  # each miRNA's own effect: linear + squared + cubed (validated in data/pilot_v3_validation/degree3)


def targets_AB(ev):
    """Meaningful targeting evidence (tier A or tier B) per miRNA, used to exclude fake pairs."""
    m = ev["tier_A_validated_and_predicted"].fillna(False).astype(bool) | \
        ev["tier_B_conserved_prediction"].fillna(False).astype(bool)
    return ev[m].groupby("mimat")["gene_id"].apply(set).to_dict()


def pair_features(S, mi, seq):
    z = {m: mi.loc[m].to_numpy(float) for m in S}
    mean = {m: z[m].mean() for m in S}
    skew = {m: stats.skew(z[m]) for m in S}
    C = mi.loc[S].T.corr()
    seed = {m: seq.get(m, "")[1:8] for m in S}
    return mean, skew, C, seed


def choose_fake_pairs(jobs, S, mi, seq, tAB, gene_ctrl_of, rng, k=K_FAKE):
    """For each true-pair job, pick k fake pairs: both miRNAs in the universe, neither targets (tier A/B)
    any real gene of the job or any of their controls, not same-seed, |r| <= 0.8, not overlapping the true pair,
    and closest to the true pair in (pair correlation, mean expression, mean |skewness|, max |skewness|)."""
    mean, skew, C, seed = pair_features(S, mi, seq)
    Sl = sorted(S)
    allpairs = [(x, y) for i, x in enumerate(Sl) for y in Sl[i + 1:]
                if seed[x] != seed[y] and abs(C.loc[x, y]) <= E.R_MAX]
    feats = np.array([[C.loc[x, y], (mean[x] + mean[y]) / 2, (abs(skew[x]) + abs(skew[y])) / 2,
                       max(abs(skew[x]), abs(skew[y]))] for x, y in allpairs])
    sd = feats.std(axis=0)
    out = []
    for a, b, real, ctrls, idx in jobs:
        genes = set(real) | {c for cs in ctrls for c in cs}
        f0 = np.array([C.loc[a, b], (mean[a] + mean[b]) / 2, (abs(skew[a]) + abs(skew[b])) / 2,
                       max(abs(skew[a]), abs(skew[b]))])
        dist = np.sqrt((((feats - f0) / sd) ** 2).sum(axis=1)) + rng.uniform(0, 1e-6, len(feats))
        chosen = []
        for j in np.argsort(dist):
            x, y = allpairs[j]
            if {x, y} & {a, b}:
                continue
            if genes & (tAB.get(x, set()) | tAB.get(y, set())):
                continue
            chosen.append((x, y))
            if len(chosen) == k:
                break
        out.append(chosen)
    return out


def fit_block(Y, za, zb, cov):
    cols = [cov, za, zb, za ** 2, zb ** 2]
    if DEGREE >= 3:
        cols += [za ** 3, zb ** 3]
    X = np.column_stack(cols + [za * zb])
    q, r = np.linalg.qr(X)
    ak = np.linalg.solve(r, q.T)[-1]
    beta = ak @ Y
    Er = Y - q @ (q.T @ Y)
    h = np.sum(q ** 2, axis=1)
    return beta / np.sqrt((ak ** 2) @ ((Er / (1 - h)[:, None]) ** 2))


def did_all(jobs, fakes, Zmi, M, cov):
    """Returns per-triplet arrays: t_true_target, t_true_ctrl_mean, t_fake_target_mean, t_fake_ctrl_mean, DiD."""
    rows = []
    for (a, b, real, ctrls, idx), fk in zip(jobs, fakes):
        genes = []
        for g, cs in zip(real, ctrls):
            genes += [g] + list(cs)
        Y = E.zs(M.loc[genes].to_numpy(float).T)
        tt = fit_block(Y, E.zs(Zmi[a]), E.zs(Zmi[b]), cov)
        tf = np.mean([fit_block(Y, E.zs(Zmi[x]), E.zs(Zmi[y]), cov) for x, y in fk], axis=0) if fk else np.full(len(genes), np.nan)
        pos = 0
        for g, cs, ti in zip(real, ctrls, idx):
            n = 1 + len(cs)
            a1, c1 = tt[pos], tt[pos + 1:pos + n].mean()
            a2, c2 = tf[pos], tf[pos + 1:pos + n].mean()
            rows.append((ti, a1, c1, a2, c2, (a1 - a2) - (c1 - c2), len(fk)))
            pos += n
    R = pd.DataFrame(rows, columns=["t_idx", "t_true_target", "t_true_ctrl", "t_fake_target", "t_fake_ctrl",
                                    "did", "n_fake"]).set_index("t_idx").sort_index()
    return R

"""Pilot v3.1 engine: fast exact computation of the v3 double-controlled statistic plus the v3.1 additions.

Builds on pilot_v2_engine (data loading, candidate set, matched placebos, covariates) and pilot_v3_engine
(fake pairs, cubic model). The per-triplet DiD values are identical to pilot_v3_engine.did_all (checked to
1e-13); this version is faster because covariates are projected out once (Frisch-Waugh-Lovell) and the
permutation is applied to the miRNA side, which is equivalent to permuting the mRNA side within plate.

v3.1 additions
  - binding-site spacing class of each triplet (TargetScan UTR positions, minimum seed-to-seed distance)
  - spacing contrast SP = mean DiD(close, 13-35 nt) - mean DiD(far, >100 nt) (pooled; shown to be biased by
    gene composition under repression, kept descriptive) and SPw, the same contrast WITHIN gene
  - gene-weighted D3 (each target gene counted once)
  - programme scores (proliferation, hepatocyte differentiation) for a sensitivity analysis
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v2_engine as E  # noqa: E402
import pilot_v3_engine as E3  # noqa: E402

CLOSE = (13, 35)          # nt, cooperative window (Saetrom et al. 2007; Grimson et al. 2007)
FAR_MIN = 101             # nt, "far" class starts here
PROGRAMS = {"proliferation": ["MKI67", "TOP2A", "CCNB1", "MCM2"],
            "hepatocyte_differentiation": ["ALB", "APOA1", "CYP3A4", "TF", "HP"]}
SEED_CONTROLS, SEED_FAKES = 20261029, 20261031


def build(d):
    """Candidate set, placebos, fake pairs and the fixed index structure used by every computation."""
    T, A, S, info = E.candidate_set(d, "A2")
    anyt = d["ev"][d["ev"]["tier_C_any_prediction_or_validation"].fillna(False).astype(bool)] \
        .groupby("mimat")["gene_id"].apply(set).to_dict()
    jobs = E.build_jobs(T, anyt, d["mr"], np.random.default_rng(SEED_CONTROLS))
    fakes = E3.choose_fake_pairs(jobs, S, d["mi"], d["seq"], E3.targets_AB(d["ev"]), None,
                                 np.random.default_rng(SEED_FAKES))
    return Setup(T, A, S, info, jobs, fakes)


class Setup:
    def __init__(self, T, A, S, info, jobs, fakes):
        self.T, self.A, self.S, self.info = T, A, S, info
        self.genes = sorted({g for j in jobs for g in j[2]} | {c for j in jobs for cs in j[3] for c in cs})
        self.gidx = {g: i for i, g in enumerate(self.genes)}
        self.mirs = sorted(S)
        self.midx = {m: i for i, m in enumerate(self.mirs)}
        self.jobs = []
        for (a, b, real, ctrls, idx), fk in zip(jobs, fakes):
            rows, blocks = [], []
            for g, cs in zip(real, ctrls):
                start = len(rows)
                rows += [self.gidx[g]] + [self.gidx[c] for c in cs]
                blocks.append((start, len(cs)))
            pairs = [(self.midx[a], self.midx[b])] + [(self.midx[x], self.midx[y]) for x, y in fk]
            self.jobs.append((np.array(rows), blocks, pairs, list(idx)))
        self.trip_idx = np.array([i for j in self.jobs for i in j[3]])
        self.trip_gene = T.loc[self.trip_idx, "gene_id"].to_numpy()
        self.n_fake = np.array([len(j[2]) - 1 for j in self.jobs])
        _, self.ginv = np.unique(self.trip_gene, return_inverse=True)

    def spacing(self, sites):
        """Minimum distance (nt) between any site of miRNA a and any site of miRNA b in the target's UTR."""
        pos = sites.groupby(["mimat", "gene_id"])["utr_start"].apply(list).to_dict()
        out = []
        for i in self.trip_idx:
            r = self.T.loc[i]
            pa, pb = pos.get((r.mirna_a, r.gene_id)), pos.get((r.mirna_b, r.gene_id))
            out.append(min(abs(x - y) for x in pa for y in pb) if pa and pb else np.nan)
        self.dist = np.array(out, float)
        self.close = (self.dist >= CLOSE[0]) & (self.dist <= CLOSE[1])
        self.far = self.dist >= FAR_MIN
        # within-gene spacing contrast: genes with at least one close and one far triplet
        self.spw_groups = []
        for g in np.unique(self.trip_gene):
            m = self.trip_gene == g
            c, f = np.where(m & self.close)[0], np.where(m & self.far)[0]
            if len(c) and len(f):
                self.spw_groups.append((c, f))
        return self.dist


def basis(z):
    return [z, z ** 2, z ** 3]


def did_vector(st, Yz, Zm, cov):
    """DiD per triplet (order st.trip_idx). Yz: genes x n z-scored (st.genes order); Zm: miRNAs x n z-scored."""
    qc, _ = np.linalg.qr(cov)
    hc = np.einsum("ij,ij->i", qc, qc)

    def res(V):
        return V - qc @ (qc.T @ V)
    cache = {}

    def bas(i):
        if i not in cache:
            cache[i] = res(np.column_stack(basis(Zm[i])))
        return cache[i]
    Yr_all = res(Yz.T)
    out = []
    for rows, blocks, pairs, idx in st.jobs:
        Yr = Yr_all[:, rows]
        ts = []
        for ia, ib in pairs:
            W = np.column_stack([bas(ia), bas(ib), res((Zm[ia] * Zm[ib])[:, None])])
            qw, rw = np.linalg.qr(W)
            ak = np.linalg.solve(rw, qw.T)[-1]
            beta = ak @ Yr
            Er = Yr - qw @ (qw.T @ Yr)
            h = hc + np.einsum("ij,ij->i", qw, qw)
            ts.append(beta / np.sqrt((ak ** 2) @ ((Er / (1 - h)[:, None]) ** 2)))
        tt, tf = ts[0], np.mean(ts[1:], axis=0)
        for start, nc in blocks:
            a1, c1 = tt[start], tt[start + 1:start + 1 + nc].mean()
            a2, c2 = tf[start], tf[start + 1:start + 1 + nc].mean()
            out.append((a1 - a2) - (c1 - c2))
    return np.array(out)


def stats_from(st, v):
    """Primary D3, gene-weighted D3, the pooled spacing contrast SP and the within-gene spacing contrast SPw
    (mean over genes having both classes of [mean DiD close - mean DiD far] within that gene)."""
    gw = (np.bincount(st.ginv, weights=v) / np.bincount(st.ginv)).mean()
    sp = v[st.close].mean() - v[st.far].mean()
    spw = np.mean([v[c].mean() - v[f].mean() for c, f in st.spw_groups])
    return {"D3": v.mean(), "D3_gene_weighted": gw, "SP": sp, "SPw": spw}


def zrows(M):
    M = np.asarray(M, float)
    return (M - M.mean(axis=1, keepdims=True)) / M.std(axis=1, ddof=1, keepdims=True)


def within_plate_perm(plates, rng):
    perm = np.arange(len(plates))
    for p in np.unique(plates):
        idx = np.where(plates == p)[0]
        perm[idx] = rng.permutation(idx)
    return perm


def permuted_inputs(tum, Zm, rng):
    """Permute the miRNA side (values + miRNA library size) within plate."""
    inv = within_plate_perm(tum["mirna_plate"].to_numpy(), rng)
    tb = tum.copy()
    tb["mirna_library"] = tum["mirna_library"].to_numpy()[inv]
    return Zm[:, inv], tb


def program_scores(d, M, genes_index):
    """Mean z-score of each programme's marker genes (columns = programmes)."""
    g = d["gfeat"]
    sym = g[g.index.isin(genes_index)].reset_index().set_index("gene_name")["gene_id"]
    cols, used = [], {}
    for k, v in PROGRAMS.items():
        ids = [sym[s] for s in v if s in sym.index]
        used[k] = [s for s in v if s in sym.index]
        cols.append(E.zs(M.loc[ids].to_numpy(float).T).mean(axis=1))
    return np.column_stack(cols), used

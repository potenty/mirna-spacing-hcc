"""Pilot v3.2 engine: v3.1 engine (unchanged) plus the corrected spacing statistic from the v3.1 audit.

The per-triplet DiD values, candidate set, placebos, fake pairs, spacing classes and the within-plate miRNA
permutation are exactly those of pilot_v31_engine. v3.2 adds:

  SPw_st  site-count-stratified, studentized within-gene spacing contrast (the H2 statistic)
          strata   : within each gene, n_sites(miRNA a) + n_sites(miRNA b) in that gene's UTR, binned 2 / 3 / >=4
          per cell : contrast = mean DiD(close) - mean DiD(far); var = s^2 (1/n_close + 1/n_far), s^2 = variance of
                     all the cell's close and far DiDs
          per gene : cells averaged with weights = number of close triplets; variances combined with squared weights
          overall  : SPw_st = mean over genes / sqrt(sum of gene variances / G^2)
          The standard error treats triplets as independent and is about 18% too small under dependence (v3.2
          check 1). It is used only to scale the statistic; the p-value comes from the within-plate miRNA
          permutation, which keeps that dependence. It is NOT a confidence interval.
  Leave-one-gene-out versions of D3 and SPw_st for the sensitivity analysis.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v31_engine as V31  # noqa: E402

E = V31.E
build, did_vector, zrows, permuted_inputs = V31.build, V31.did_vector, V31.zrows, V31.permuted_inputs
CLOSE, FAR_MIN, PROGRAMS = V31.CLOSE, V31.FAR_MIN, V31.PROGRAMS
SITE_BIN_CAP = 4
LOO_GENES = ["PTEN", "BCL2L11", "SOCS1"]


def setup_spacing(st, sites):
    """Spacing classes (v3.1) plus site-count strata and the cells used by SPw_st."""
    st.spacing(sites)
    ns = sites.groupby(["mimat", "gene_id"]).size().to_dict()
    Tt = st.T.loc[st.trip_idx]
    na = np.array([ns[(a, g)] for a, g in zip(Tt.mirna_a, Tt.gene_id)])
    nb = np.array([ns[(b, g)] for b, g in zip(Tt.mirna_b, Tt.gene_id)])
    st.site_bin = np.minimum(na + nb, SITE_BIN_CAP)
    st.cells = []                     # (gene_id, close positions, far positions) per gene x site-count cell
    for g in np.unique(st.trip_gene):
        m = st.trip_gene == g
        for s in np.unique(st.site_bin[m]):
            mm = m & (st.site_bin == s)
            c, f = np.where(mm & st.close)[0], np.where(mm & st.far)[0]
            if len(c) and len(f):
                st.cells.append((g, c, f))
    return st


def gene_contrasts(v, cells, drop=None):
    """Per-gene stratified contrast and its formula variance. Returns dict gene -> (contrast, variance, n_close)."""
    acc = {}
    for g, c, f in cells:
        if g == drop:
            continue
        x = v[np.concatenate([c, f])]
        acc.setdefault(g, []).append((len(c), v[c].mean() - v[f].mean(), x.var(ddof=1) * (1 / len(c) + 1 / len(f))))
    out = {}
    for g, L in acc.items():
        W = sum(w for w, _, _ in L)
        out[g] = (sum(w * x for w, x, _ in L) / W, sum((w / W) ** 2 * vv for w, _, vv in L), W)
    return out


def spw_st(v, cells, drop=None):
    gc = gene_contrasts(v, cells, drop)
    est = np.array([x[0] for x in gc.values()]); var = np.array([x[1] for x in gc.values()])
    return est.mean() / np.sqrt(var.sum() / len(var) ** 2)


def stats_from(st, v, loo_ids=()):
    """v3.1 statistics (D3, D3_gene_weighted, SP, SPw) plus SPw_st and leave-one-gene-out D3 / SPw_st."""
    out = V31.stats_from(st, v)
    out["SPw_st"] = spw_st(v, st.cells)
    for sym, gid in loo_ids:
        keep = st.trip_gene != gid
        out[f"D3_without_{sym}"] = v[keep].mean()
        out[f"SPw_st_without_{sym}"] = spw_st(v, st.cells, drop=gid)
    return out


def holm(p1, p2, alpha=0.05):
    """Holm adjustment for two p-values. Returns adjusted p-values; reject where adjusted p <= alpha."""
    p = np.array([p1, p2]); o = np.argsort(p)
    adj = np.empty(2)
    adj[o[0]] = min(1.0, 2 * p[o[0]])
    adj[o[1]] = min(1.0, max(adj[o[0]], p[o[1]]))
    return adj

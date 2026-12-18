"""v3.1 audit, simulation set 8: fresh independent datasets (new seed), old and new scenarios, old and proposed tests.

Datasets are built exactly as in sim7 (within-plate bootstrap of the miRNA side, independent within-plate bootstrap of
the mRNA side, random pairing, then planted signal), but with a NEW seed, so they are independent of sim7.

Per dataset:
  observed DiD vector -> D3, SPw, SPw_s (site-count-stratified within-gene contrast)
  * within-gene LABEL permutation (9999): close/far labels shuffled within gene (SPw_LP) or within gene x site-count
    bin (SPw_s_SLP). Conditions on the observed DiDs, so ordinary miRNA-mRNA association and any cooperation that does not
    depend on spacing are kept in the null.
  * studentized versions SPw_t, SPw_s_t (added after the label permutation was found anticonservative under N0)
  * for the first N_MP datasets: the plan's miRNA-side within-plate permutation (B_MP = 39; 199 for N0 and Thr so the
    39-vs-larger-B question can be checked on identical datasets) for D3, SPw and SPw_s.
One-sided p in the cooperative direction (statistic small), p = (1 + #{null <= obs}) / (B + 1).

Scenarios (H1 = any pair-specific cooperation, H2 = spacing-dependent cooperation)
  N0, Rep, Sat, Thr          H1 null, H2 null (as sim7)
  RepSites                   additive repression 0.10 SD per SITE (site-dose), H1/H2 null
  JointThrSites              target-level threshold on the site-weighted miRNA load: 0.4*max(L-0.5,0); joint
                             nonlinearity, not spacing dependent -> H2 null
  CoopUni                    cooperation 0.2 SD in random 5% of triplets (as sim7) -> H2 null
  CoopUniStrong              cooperation 0.2 SD in random 20% of triplets -> H2 null
  CoopSites                  cooperation 0.2 SD in 10% of triplets drawn with prob. proportional to n_a*n_b sites ->
                             H2 null but confounded with spacing (close triplets have more sites)
  ProgNeg, ProgNegClose      hidden programme (as sim7)
  CoopCloseWeak/2/3          cooperation 0.15/0.20/0.30 SD in 40% of close-site triplets -> H2 true (power)
"""
import json, os, sys, time
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import pilot_v31_engine as V
E = V.E
OUT = os.path.join("data", "pilot_v31_audit", "sim8")
os.makedirs(OUT, exist_ok=True)
SEED = 20261120
B_LP = 9999
N_MP = 30
CODES = {"N0": 0, "Rep": 1, "Sat": 2, "Thr": 3, "CoopUni": 4, "ProgNeg": 5, "ProgNegClose": 6, "CoopClose2": 7,
         "CoopClose3": 8, "CoopSites": 9, "JointThrSites": 10, "RepSites": 11, "CoopCloseWeak": 12, "CoopUniStrong": 13}
B_MP = {"N0": 199, "Thr": 199}


def label_groups(st, strata):
    """cells: (gene_number, close_idx, far_idx); weights: close count within gene."""
    cells = []
    for gi, g in enumerate(np.unique(st.trip_gene)):
        m = st.trip_gene == g
        for s in np.unique(strata[m]):
            mm = m & (strata == s)
            c, f = np.where(mm & st.close)[0], np.where(mm & st.far)[0]
            if len(c) and len(f):
                cells.append((gi, c, f))
    return cells


def contrast(v, cells):
    genes = {}
    for gi, c, f in cells:
        genes.setdefault(gi, []).append((len(c), v[c].mean() - v[f].mean()))
    return np.mean([sum(w * x for w, x in L) / sum(w for w, _ in L) for L in genes.values()])


def contrast_t(v, cells):
    """Studentized within-gene contrast: contrast / SE, SE from the within-cell spread of the observed DiDs
    (pooled variance of the cell's close and far triplets). Heterogeneity in the DiDs (e.g. spacing-independent
    cooperation in some triplets) inflates the SE as well as the contrast, so the miRNA-permutation null of the
    ratio is less sensitive to it."""
    genes = {}
    for gi, c, f in cells:
        x = v[np.concatenate([c, f])]
        s2 = x.var(ddof=1) if len(x) > 1 else np.nan
        genes.setdefault(gi, []).append((len(c), v[c].mean() - v[f].mean(), s2 * (1 / len(c) + 1 / len(f))))
    est, var = [], []
    for L in genes.values():
        W = sum(w for w, _, _ in L)
        est.append(sum(w * x for w, x, _ in L) / W)
        var.append(sum((w / W) ** 2 * vv for w, _, vv in L))
    return np.mean(est) / np.sqrt(np.sum(var) / len(var) ** 2)


def label_null(v, cells, rng, B):
    """Vectorised within-cell label permutation of the contrast."""
    genes = {}
    for gi, c, f in cells:
        pool = np.concatenate([c, f]); k = len(c); x = v[pool]
        sel = rng.random((B, len(pool))).argpartition(k - 1, axis=1)[:, :k] if k < len(pool) else None
        cm = x[sel].mean(axis=1)
        fm = (x.sum() - x[sel].sum(axis=1)) / (len(pool) - k)
        genes.setdefault(gi, []).append((k, cm - fm))
    return np.mean([sum(w * x for w, x in L) / sum(w for w, _ in L) for L in genes.values()], axis=0)


def p1(obs, null):
    return (1 + np.sum(null <= obs)) / (len(null) + 1)


def main(plan, tag, r0=0, mp_all=False):
    d = E.load(); tum = d["tum"]
    st = V.build(d)
    sites = pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet"))
    st.spacing(sites)
    nsite = sites.groupby(["mimat", "gene_id"]).size().to_dict()
    T, A = st.T, st.A
    Tt = T.loc[st.trip_idx]
    na = np.array([nsite[(a, g)] for a, g in zip(Tt.mirna_a, Tt.gene_id)])
    nb = np.array([nsite[(b, g)] for b, g in zip(Tt.mirna_b, Tt.gene_id)])
    sbin = np.minimum(na + nb, 4)
    cells_w = label_groups(st, np.zeros(len(sbin)))
    cells_s = label_groups(st, sbin)
    assert abs(contrast(np.arange(len(sbin), dtype=float), cells_w) - V.stats_from(st, np.arange(len(sbin), dtype=float))["SPw"]) < 1e-9
    targ = sorted(set(T.gene_id)); tset = set(targ)
    ctrl = [g for g in st.genes if g not in tset]
    ti = np.array([st.gidx[g] for g in targ]); ci = np.array([st.gidx[g] for g in ctrl])
    regA = A[A.gene_id.isin(targ)].groupby("gene_id")["mimat"].apply(list).to_dict()
    pairs_all = T[["mirna_a", "mirna_b"]].drop_duplicates().to_numpy()
    close_idx = st.trip_idx[st.close]
    pairs_close = T.loc[close_idx, ["mirna_a", "mirna_b"]].drop_duplicates().to_numpy()
    MI = d["mi"].loc[st.mirs].to_numpy(float)
    MR = d["mr"].loc[st.genes].to_numpy(float)
    plates = tum["mirna_plate"].to_numpy()
    by_plate = {p: np.where(plates == p)[0] for p in sorted(np.unique(plates))}
    order_plates = np.concatenate([[p] * len(by_plate[p]) for p in by_plate])
    psite = (na * nb) / (na * nb).sum()

    def stats(v):
        return {"D3": v.mean(), "SPw": contrast(v, cells_w), "SPw_s": contrast(v, cells_s),
                "SPw_t": contrast_t(v, cells_w), "SPw_s_t": contrast_t(v, cells_s)}
    rows = []; dids = []; t0 = time.time()
    bmp = B_MP if tag in ("n0", "thr") else {}
    for scen, nrep in plan:
        for r in range(r0, nrep):
            rng = np.random.default_rng([SEED, CODES[scen], r])
            im = np.concatenate([rng.choice(by_plate[p], len(by_plate[p]), replace=True) for p in by_plate])
            ig = np.concatenate([rng.choice(by_plate[p], len(by_plate[p]), replace=True) for p in by_plate])
            Zm = V.zrows(MI[:, im])
            G = MR[:, ig].copy(); sd = G.std(axis=1, ddof=1)
            tt = tum.iloc[im].reset_index(drop=True).copy()
            tt["mirna_plate"] = order_plates
            tt["mrna_library"] = tum["mrna_library"].to_numpy()[ig]
            z = lambda m: Zm[st.midx[m]]
            if scen in ("Rep", "Sat", "Thr", "CoopUni", "CoopUniStrong", "CoopSites", "CoopClose2", "CoopClose3", "CoopCloseWeak"):
                for g in targ:
                    if scen == "Sat":
                        eff = 0.20 * np.sum([np.tanh(2.5 * z(m)) for m in regA[g]], axis=0)
                    elif scen == "Thr":
                        eff = 0.30 * np.sum([np.maximum(z(m) - 0.5, 0) for m in regA[g]], axis=0)
                    else:
                        eff = 0.20 * np.sum([z(m) for m in regA[g]], axis=0)
                    G[st.gidx[g]] -= sd[st.gidx[g]] * eff
            if scen in ("RepSites", "JointThrSites"):
                for g in targ:
                    L = np.sum([nsite.get((m, g), 1) * z(m) for m in regA[g]], axis=0)
                    if scen == "RepSites":
                        eff = 0.10 * L
                    else:
                        Ls = L / L.std(ddof=1)
                        eff = 0.40 * np.maximum(Ls - 0.5, 0)
                    G[st.gidx[g]] -= sd[st.gidx[g]] * eff
            if scen in ("ProgNeg", "ProgNegClose"):
                pool = pairs_all if scen == "ProgNeg" else pairs_close
                sel = pool[rng.choice(len(pool), min(10, len(pool)), replace=False)]
                F = np.sum([z(a) * z(b) for a, b in sel], axis=0)
                F = (F - F.mean()) / F.std(ddof=1)
                lt = rng.normal(-0.30, 0.15, len(ti)); lc = rng.normal(0.0, 0.15, len(ci))
                G[ti] += (lt * sd[ti])[:, None] * F[None, :]
                G[ci] += (lc * sd[ci])[:, None] * F[None, :]
            pl = None
            if scen == "CoopUni":
                pl = rng.choice(st.trip_idx, int(0.05 * len(st.trip_idx)), replace=False); dl = 0.20
            elif scen == "CoopUniStrong":
                pl = rng.choice(st.trip_idx, int(0.20 * len(st.trip_idx)), replace=False); dl = 0.20
            elif scen == "CoopSites":
                pl = rng.choice(st.trip_idx, int(0.10 * len(st.trip_idx)), replace=False, p=psite); dl = 0.20
            elif scen in ("CoopClose2", "CoopClose3", "CoopCloseWeak"):
                pl = rng.choice(close_idx, int(0.40 * len(close_idx)), replace=False)
                dl = {"CoopClose2": 0.20, "CoopClose3": 0.30, "CoopCloseWeak": 0.15}[scen]
            if pl is not None:
                for i in pl:
                    x = T.loc[i]
                    G[st.gidx[x.gene_id]] -= dl * sd[st.gidx[x.gene_id]] * z(x.mirna_a) * z(x.mirna_b)
            Yz = V.zrows(G)
            v = V.did_vector(st, Yz, Zm, E.covariates(tt))
            obs = stats(v); dids.append(v)
            rl = np.random.default_rng([SEED, CODES[scen], r, 1])
            row = {"scenario": scen, "rep": r, **obs,
                   "p_SPw_LP": p1(obs["SPw"], label_null(v, cells_w, rl, B_LP)),
                   "p_SPw_s_SLP": p1(obs["SPw_s"], label_null(v, cells_s, rl, B_LP))}
            if r < N_MP or mp_all:
                B = bmp.get(scen, 39)
                rp = np.random.default_rng([SEED, CODES[scen], r, 2])
                null = {k: [] for k in obs}
                for b in range(B):
                    Zb, tb = V.permuted_inputs(tt, Zm, rp)
                    s = stats(V.did_vector(st, Yz, Zb, E.covariates(tb)))
                    for k in obs:
                        null[k].append(s[k])
                for k in obs:
                    nk = np.array(null[k])
                    row[f"p_{k}_MP"] = p1(obs[k], nk[:39])
                    row[f"z_{k}_MP"] = (obs[k] - nk[:39].mean()) / nk[:39].std(ddof=1)
                    if B > 39:
                        row[f"p_{k}_MP{B}"] = p1(obs[k], nk)
            rows.append(row)
            if r % 10 == 9:
                pd.DataFrame(rows).to_csv(os.path.join(OUT, f"sim8_{tag}.csv"), index=False)
        np.save(os.path.join(OUT, f"did_{tag}.npy"), np.array(dids))
        print(f"{tag} {scen}: {nrep} datasets ({time.time() - t0:.0f}s)", flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, f"sim8_{tag}.csv"), index=False)
    json.dump({"seed": SEED, "B_label": B_LP, "B_mirna_perm": 39, "B_mirna_perm_large": B_MP, "n_mirna_perm_datasets": N_MP,
               "plan": plan, "site_bins": "n_sites(a)+n_sites(b) in {2,3,>=4}", "cells_within": len(cells_w),
               "cells_stratified": len(cells_s), "close_used_stratified": int(sum(len(c) for _, c, _ in cells_s))},
              open(os.path.join(OUT, f"sim8_{tag}_settings.json"), "w"), indent=2)


if __name__ == "__main__":
    N = 100
    plans = {"n0": [("N0", N)], "thr": [("Thr", N)], "n0b": [("N0", N)], "thrb": [("Thr", N)],
             "c1": [("Rep", N), ("Sat", N), ("CoopUni", N)],
             "c2": [("CoopUniStrong", N), ("CoopSites", N), ("ProgNegClose", N)],
             "c3": [("RepSites", N), ("JointThrSites", N), ("ProgNeg", N)],
             "c4": [("CoopCloseWeak", N), ("CoopClose2", N), ("CoopClose3", N)],
             "quick": [("CoopSites", 2), ("JointThrSites", 1)]}
    if sys.argv[1].startswith("ext"):
        # extension: miRNA-permutation tests on datasets 30-59 (identical datasets to the main runs, same seeds)
        ext = {"ext1": [("N0", 60), ("CoopSites", 60)], "ext2": [("CoopUniStrong", 60), ("Thr", 60)],
               "ext3": [("RepSites", 60), ("CoopUni", 60)]}
        main(ext[sys.argv[1]], sys.argv[1], r0=30, mp_all=True); sys.exit()
    if sys.argv[1] == "quick":
        N_MP = 1; B_MP = {}
    main(plans[sys.argv[1]], sys.argv[1])

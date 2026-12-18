"""Check 2 (before v3.2): power of SPw_st under weaker, sparser, heterogeneous spacing cooperation.

Datasets as in sim7/sim8 (within-plate bootstrap of each side, random pairing) with background linear repression
(0.20 SD per validated miRNA), plus cooperation planted in a SUBSET of close-site triplets with HETEROGENEOUS strength:
each chosen triplet gets delta_i ~ Exponential(mean = mu) SD per unit z_a*z_b (many small effects, a few larger).
New seed 20261122. Each dataset tested with the plan's within-plate miRNA permutation, B = 39, one-sided, p <= 0.05
(power at B = 39 is a slight underestimate of power at 999).

Scenarios
  Sp{f}_{mu}   fraction f of close-site triplets cooperate, mean strength mu: f in {10, 25}%, mu in {0.05, 0.10, 0.15}
  Genes3       every close-site triplet in 3 random SPw genes cooperates, Exponential(mean 0.10) (gene-clustered)
  Mixed        25% of close-site triplets AND 5% of far-site triplets cooperate, Exponential(mean 0.10)
               (spacing preference, not exclusivity)
Statistics: D3; SPw (v3.1); SPw_st (audit/v3.2: site-stratified, within-cell SE); SPw_gt (site-stratified, gene-level SE).
"""
import json, os, sys, time
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "data", "pilot_v31_audit", "code"))
os.chdir(ROOT)
import pilot_v31_engine as V
import sim8_audit as S
E = V.E
OUT = os.path.join("data", "pilot_v32_checks", "sim9")
os.makedirs(OUT, exist_ok=True)
SEED, B, N = 20261122, 39, 30
SCEN = {"Sp10_0.05": (0.10, 0.05), "Sp10_0.10": (0.10, 0.10), "Sp10_0.15": (0.10, 0.15),
        "Sp25_0.05": (0.25, 0.05), "Sp25_0.10": (0.25, 0.10), "Sp25_0.15": (0.25, 0.15),
        "Genes3": (None, 0.10), "Mixed": (0.25, 0.10)}
CODES = {k: i for i, k in enumerate(SCEN)}


def gene_t(v, cells):
    acc = {}
    for gi, c, f in cells:
        acc.setdefault(gi, []).append((len(c), v[c].mean() - v[f].mean()))
    cg = np.array([sum(w * x for w, x in L) / sum(w for w, _ in L) for L in acc.values()])
    return cg.mean() / (cg.std(ddof=1) / np.sqrt(len(cg)))


def main(names, tag):
    d = E.load(); tum = d["tum"]
    st = V.build(d)
    sites = pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet"))
    st.spacing(sites)
    ns = sites.groupby(["mimat", "gene_id"]).size().to_dict()
    T, A = st.T, st.A
    Tt = T.loc[st.trip_idx]
    sbin = np.minimum(np.array([ns[(a, g)] for a, g in zip(Tt.mirna_a, Tt.gene_id)])
                      + np.array([ns[(b, g)] for b, g in zip(Tt.mirna_b, Tt.gene_id)]), 4)
    cells_w = S.label_groups(st, np.zeros(len(sbin))); cells_s = S.label_groups(st, sbin)
    targ = sorted(set(T.gene_id))
    regA = A[A.gene_id.isin(targ)].groupby("gene_id")["mimat"].apply(list).to_dict()
    close_pos = np.where(st.close)[0]; far_pos = np.where(st.far)[0]
    spw_genes = sorted({st.trip_gene[c[0]] for _, c, _ in cells_s})
    MI = d["mi"].loc[st.mirs].to_numpy(float); MR = d["mr"].loc[st.genes].to_numpy(float)
    plates = tum["mirna_plate"].to_numpy()
    by_plate = {p: np.where(plates == p)[0] for p in sorted(np.unique(plates))}
    order_plates = np.concatenate([[p] * len(by_plate[p]) for p in by_plate])

    def stats(v):
        return {"D3": v.mean(), "SPw": S.contrast(v, cells_w), "SPw_st": S.contrast_t(v, cells_s), "SPw_gt": gene_t(v, cells_s)}
    rows = []; t0 = time.time()
    for scen in names:
        f, mu = SCEN[scen]
        for r in range(N):
            rng = np.random.default_rng([SEED, CODES[scen], r])
            im = np.concatenate([rng.choice(by_plate[p], len(by_plate[p]), replace=True) for p in by_plate])
            ig = np.concatenate([rng.choice(by_plate[p], len(by_plate[p]), replace=True) for p in by_plate])
            Zm = V.zrows(MI[:, im]); G = MR[:, ig].copy(); sd = G.std(axis=1, ddof=1)
            tt = tum.iloc[im].reset_index(drop=True).copy()
            tt["mirna_plate"] = order_plates; tt["mrna_library"] = tum["mrna_library"].to_numpy()[ig]
            z = lambda m: Zm[st.midx[m]]
            for g in targ:
                G[st.gidx[g]] -= sd[st.gidx[g]] * 0.20 * np.sum([z(m) for m in regA[g]], axis=0)
            if scen == "Genes3":
                gs = set(rng.choice(spw_genes, 3, replace=False))
                pos = np.array([p for p in close_pos if st.trip_gene[p] in gs])
            else:
                pos = rng.choice(close_pos, max(1, int(round(f * len(close_pos)))), replace=False)
                if scen == "Mixed":
                    pos = np.concatenate([pos, rng.choice(far_pos, int(round(0.05 * len(far_pos))), replace=False)])
            delta = rng.exponential(mu, len(pos))
            for p, dl in zip(pos, delta):
                x = T.loc[st.trip_idx[p]]
                G[st.gidx[x.gene_id]] -= dl * sd[st.gidx[x.gene_id]] * z(x.mirna_a) * z(x.mirna_b)
            Yz = V.zrows(G)
            obs = stats(V.did_vector(st, Yz, Zm, E.covariates(tt)))
            rp = np.random.default_rng([SEED, CODES[scen], r, 2])
            null = {k: [] for k in obs}
            for b in range(B):
                Zb, tb = V.permuted_inputs(tt, Zm, rp)
                s = stats(V.did_vector(st, Yz, Zb, E.covariates(tb)))
                for k in obs:
                    null[k].append(s[k])
            row = {"scenario": scen, "rep": r, "n_planted": len(pos), "n_planted_close": int(np.isin(pos, close_pos).sum()),
                   "mean_delta": float(delta.mean()), **obs}
            for k in obs:
                row[f"p_{k}"] = S.p1(obs[k], np.array(null[k]))
            rows.append(row)
            if r % 10 == 9:
                pd.DataFrame(rows).to_csv(os.path.join(OUT, f"sim9_{tag}.csv"), index=False)
        print(f"{tag} {scen}: {N} datasets ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"sim9_{tag}.csv"), index=False)
    json.dump({"seed": SEED, "B": B, "datasets_per_scenario": N, "scenarios": {k: SCEN[k] for k in names},
               "background": "linear repression 0.20 SD per validated miRNA", "n_close": len(close_pos)},
              open(os.path.join(OUT, f"sim9_{tag}_settings.json"), "w"), indent=2)


if __name__ == "__main__":
    batches = {"a": ["Sp10_0.05", "Sp25_0.05", "Sp10_0.10", "Genes3"], "b": ["Sp25_0.10", "Sp10_0.15", "Sp25_0.15", "Mixed"]}
    if sys.argv[1] == "quick":
        N = 1; B = 3; main(["Sp10_0.05", "Genes3"], "quick")
    else:
        main(batches[sys.argv[1]], sys.argv[1])

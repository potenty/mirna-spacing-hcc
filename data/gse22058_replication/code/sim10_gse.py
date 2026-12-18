"""Replication check: calibration and power of D3 and SPw_st in GSE22058 (n = 96, batches S2-S5).
Datasets: within-batch bootstrap of the miRNA side and, independently, of the mRNA side (random pairing, so no real
miRNA-mRNA link), then planted signal; each tested with 39 within-batch permutations, one-sided p <= 0.05.
Seed 20261123. Scenarios:
  N0            nothing
  Rep           repression 0.20 SD per validated miRNA
  CoopUniStrong Rep + cooperation 0.20 SD in a random 20% of triplets (spacing-independent; H2 null)
  Sp25_0.10     Rep + cooperation in 25% of close-site triplets, Exponential(mean 0.10 SD)
  Sp25_0.15     Rep + same, mean 0.15 SD
  Strong        Rep + cooperation 0.30 SD in 40% of close-site triplets
"""
import json, os, sys, time
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import gse22058_engine as R
import pilot_v32_engine as V
OUT = os.path.join("data", "gse22058_replication", "sim10"); os.makedirs(OUT, exist_ok=True)
SEED, B, N = 20261123, 39, 30
R0 = int(os.environ.get("SIM10_R0", "0"))   # first replicate index (extension runs use 30 and 60)
CODES = {"N0": 0, "Rep": 1, "CoopUniStrong": 2, "Sp25_0.10": 3, "Sp25_0.15": 4, "Strong": 5}


def main(names, tag):
    dt, dg = R.load(); st = R.build(dt, dg)
    tum = dg["tum"]; T, A = st.T, st.A
    targ = sorted(set(T.gene_id))
    regA = A[A.gene_id.isin(targ)].groupby("gene_id")["mimat"].apply(list).to_dict()
    close_pos = np.where(st.close)[0]
    MI = dg["mi"].loc[st.mirs].to_numpy(float); MR = dg["mr"].loc[st.genes].to_numpy(float)
    b = tum["batch"].to_numpy(); by = {x: np.where(b == x)[0] for x in sorted(set(b))}
    order = np.concatenate([by[x] for x in by])
    tt = tum.iloc[order].reset_index(drop=True)
    cov = R.covariates(tt)
    rows = []; t0 = time.time()
    for scen in names:
        for r in range(R0, R0 + N):
            rng = np.random.default_rng([SEED, CODES[scen], r])
            im = np.concatenate([rng.choice(by[x], len(by[x]), replace=True) for x in by])
            ig = np.concatenate([rng.choice(by[x], len(by[x]), replace=True) for x in by])
            Zm = V.zrows(MI[:, im]); G = MR[:, ig].copy(); sd = G.std(axis=1, ddof=1)
            z = lambda m: Zm[st.midx[m]]
            if scen != "N0":
                for g in targ:
                    G[st.gidx[g]] -= sd[st.gidx[g]] * 0.20 * np.sum([z(m) for m in regA.get(g, [])], axis=0) if g in regA else 0
            pos, dl = [], []
            if scen == "CoopUniStrong":
                pos = rng.choice(len(st.trip_idx), int(0.20 * len(st.trip_idx)), replace=False); dl = np.full(len(pos), 0.20)
            elif scen.startswith("Sp25"):
                pos = rng.choice(close_pos, int(round(0.25 * len(close_pos))), replace=False)
                dl = rng.exponential(float(scen.split("_")[1]), len(pos))
            elif scen == "Strong":
                pos = rng.choice(close_pos, int(round(0.40 * len(close_pos))), replace=False); dl = np.full(len(pos), 0.30)
            for p, d_ in zip(pos, dl):
                x = T.loc[st.trip_idx[p]]
                G[st.gidx[x.gene_id]] -= d_ * sd[st.gidx[x.gene_id]] * z(x.mirna_a) * z(x.mirna_b)
            Yz = V.zrows(G)
            obs = V.stats_from(st, V.did_vector(st, Yz, Zm, cov))
            rp = np.random.default_rng([SEED, CODES[scen], r, 2])
            null = {k: [] for k in ["D3", "SPw_st"]}
            for _ in range(B):
                Zb, _t = R.permuted_inputs(tt, Zm, rp)
                s = V.stats_from(st, V.did_vector(st, Yz, Zb, cov))
                for k in null:
                    null[k].append(s[k])
            row = {"scenario": scen, "rep": r}
            for k in null:
                row[k] = obs[k]; row[f"p_{k}"] = (1 + np.sum(np.array(null[k]) <= obs[k])) / (B + 1)
            rows.append(row)
        print(f"{tag} {scen}: {N} datasets ({time.time() - t0:.0f}s)", flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, f"sim10_{tag}{'' if R0 == 0 else '_r' + str(R0)}.csv"), index=False)
    json.dump({"seed": SEED, "B": B, "N": N, "scenarios": names, "n_tumours": len(tum), "triplets": len(st.trip_idx),
               "close": int(st.close.sum())}, open(os.path.join(OUT, f"sim10_{tag}{'' if R0 == 0 else '_r' + str(R0)}_settings.json"), "w"), indent=2)


if __name__ == "__main__":
    batches = {"a": ["N0", "Rep", "CoopUniStrong"], "b": ["Sp25_0.10", "Sp25_0.15", "Strong"], "n0": ["N0"]}
    if sys.argv[1] == "quick":
        N = 1; B = 2; main(["Rep", "Strong"], "quick")
    else:
        main(batches[sys.argv[1]], sys.argv[1])

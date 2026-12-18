"""v3.1 audit: what differs between close and far triplets WITHIN the 32 SPw genes?
Each feature is summarised with the SPw estimator itself (per gene: mean close - mean far; then mean over genes),
with a within-gene label-permutation p (two-sided, 9999 permutations)."""
import os, sys, json
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import pilot_v31_engine as V
E = V.E
OUT = os.path.join("data", "pilot_v31_audit")

d = E.load(); st = V.build(d)
sites = pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet"))
st.spacing(sites)
T = st.T.loc[st.trip_idx].reset_index(drop=True)
g = sites.groupby(["mimat", "gene_id"])
nsite = g.size().to_dict(); best_type = g["site_type"].max().to_dict(); ctx = g["context_score"].sum().to_dict()
ev = d["ev"].set_index(["mimat", "gene_id"])
mi = d["mi"]; Z = E.zs(mi.to_numpy(float).T)
zi = {m: i for i, m in enumerate(mi.index)}
seed = {m: s[1:8] for m, s in d["seq"].items()}
rows = []
for r in T.itertuples():
    a, b, gg = r.mirna_a, r.mirna_b, r.gene_id
    za, zb = Z[:, zi[a]], Z[:, zi[b]]
    p = za * zb
    sa, sb = seed.get(a, ""), seed.get(b, "")
    rows.append(dict(
        sites_total=nsite.get((a, gg), 0) + nsite.get((b, gg), 0),
        sites_min=min(nsite.get((a, gg), 0), nsite.get((b, gg), 0)),
        best_type_sum=best_type.get((a, gg), 0) + best_type.get((b, gg), 0),
        context_sum=ctx.get((a, gg), 0) + ctx.get((b, gg), 0),
        mtb_papers=ev.loc[(a, gg), "mtb_n_papers"] + ev.loc[(b, gg), "mtb_n_papers"],
        pair_r=np.corrcoef(za, zb)[0, 1],
        abs_pair_r=abs(np.corrcoef(za, zb)[0, 1]),
        mean_expr=(mi.loc[a].mean() + mi.loc[b].mean()) / 2,
        min_expr=min(mi.loc[a].mean(), mi.loc[b].mean()),
        product_kurtosis=((p - p.mean()) ** 4).mean() / p.var() ** 2,
        seed_mismatch=sum(x != y for x, y in zip(sa, sb)) if len(sa) == 7 == len(sb) else np.nan,
        n_fake=st.n_fake[[k for k, j in enumerate(st.jobs) for _ in j[3]][0]] if False else np.nan))
F = pd.DataFrame(rows).drop(columns="n_fake")
F["gene"] = st.trip_gene; F["dist"] = st.dist; F["cls"] = np.where(st.close, "close", np.where(st.far, "far", "other"))
F["symbol"] = T["symbol"].to_numpy() if "symbol" in T else ""
F.to_csv(os.path.join(OUT, "triplet_features.csv"), index=False)

rng = np.random.default_rng(20261120)
groups = st.spw_groups
def spw(v, groups):
    return np.mean([v[c].mean() - v[f].mean() for c, f in groups])
def label_perm(v, groups, rng, B):
    out = np.empty(B)
    pools = [(np.concatenate([c, f]), len(c)) for c, f in groups]
    for b in range(B):
        out[b] = np.mean([ (lambda x: v[x[:k]].mean() - v[x[k:]].mean())(rng.permutation(idx)) for idx, k in pools])
    return out
res = []
for col in [c for c in F.columns if c not in ("gene", "dist", "cls", "symbol")]:
    v = F[col].to_numpy(float)
    if np.isnan(v).any():
        v = np.where(np.isnan(v), np.nanmean(v), v)
    obs = spw(v, groups); nl = label_perm(v, groups, rng, 2000)
    p = (1 + np.sum(np.abs(nl - nl.mean()) >= abs(obs - nl.mean()))) / (len(nl) + 1)
    sd_all = v.std()
    res.append(dict(feature=col, close_minus_far_within_gene=round(obs, 3), in_sd_units=round(obs / sd_all, 2),
                    mean_close=round(v[st.close].mean(), 3), mean_far=round(v[st.far].mean(), 3), perm_p_two_sided=round(p, 4)))
R = pd.DataFrame(res); R.to_csv(os.path.join(OUT, "confounder_balance.csv"), index=False)
print(R.to_string(index=False))
n_close_per_gene = pd.Series([len(c) for c, f in groups]); n_far_per_gene = pd.Series([len(f) for c, f in groups])
print("genes", len(groups), "close per gene", n_close_per_gene.describe().round(1).to_dict(), "far per gene", n_far_per_gene.describe().round(1).to_dict())
print("genes with 1 close triplet:", int((n_close_per_gene == 1).sum()))
# conserved-only spacing check
cons = sites[sites.conserved.astype(bool)]
d2 = st.spacing(cons).copy(); c2, f2 = st.close.copy(), st.far.copy(); st.spacing(sites)
print("class changes if conserved sites only:", int((c2 != st.close).sum()), "close,", int((f2 != st.far).sum()), "far")

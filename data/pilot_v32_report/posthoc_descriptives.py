"""POST HOC, descriptive only (not in the locked plan; cannot change any v3.2 decision).
1. SPw_st without TET2 (the largest single gene contrast), z against the primary permutation null.
2. Tail balance of per-triplet permutation p: is the excess of small p-values one-sided (cooperative direction) or
   do both tails have excess (overdispersion from correlated triplets)?"""
import os, sys
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import pilot_v32_engine as V
R = os.path.join("data", "pilot_v32_results")
d = V.E.load(); st = V.build(d); V.setup_spacing(st, pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet")))
t = pd.read_csv(os.path.join(R, "triplet_did.csv")); assert (t.t_idx.to_numpy() == st.trip_idx).all()
v = t.did.to_numpy(); null = pd.read_csv(os.path.join(R, "permutation_null.csv"))
gid = {d["gfeat"]["gene_name"].get(g, g): g for g in np.unique(st.trip_gene)}
out = []
for drop in [None, "TET2", "FOXP1", "FOXO3"]:
    val = V.spw_st(v, st.cells, drop=gid.get(drop) if drop else None)
    out.append(f"SPw_st{'' if drop is None else ' without ' + drop}: {val:.3f}; z vs primary null "
               f"{(val - null.SPw_st.mean()) / null.SPw_st.std(ddof=1):.2f}")
c = pd.read_csv(os.path.join(R, "candidate_triplets.csv"))
lo = (c.perm_p <= 0.05).mean(); hi = (c.perm_p >= 0.95).mean()
out.append(f"per-triplet p <= 0.05 (cooperative tail): {lo:.1%}; p >= 0.95 (opposite tail): {hi:.1%}; 5% each expected if independent and null")
out.append(f"close triplets p <= 0.05: {(c[c.close].perm_p <= .05).mean():.1%}; far: {(c[c.far].perm_p <= .05).mean():.1%}")
txt = "\n".join(out); print(txt)
open(os.path.join("data", "pilot_v32_report", "posthoc_descriptives.txt"), "w").write("POST HOC, DESCRIPTIVE ONLY\n" + txt + "\n")

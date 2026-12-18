"""Mechanism check on all 100 datasets per scenario (no permutation needed): how the observed spacing statistics
are distributed under each scenario, relative to N0 (where the observed spread IS the permutation-null spread).
A ratio sd(scenario)/sd(N0) > 1 with mean ~0 means the statistic is inflated by signal unrelated to spacing,
which a no-association permutation null cannot reproduce."""
import glob, os
import numpy as np, pandas as pd
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sim8")
df = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(D, "sim8_*.csv")) if "ext" not in f and not f.endswith(("_n0.csv", "_thr.csv"))])
base = df[df.scenario == "N0"]
rows = []
for sc, g in df.groupby("scenario"):
    r = {"scenario": sc, "n": len(g)}
    for k in ["SPw", "SPw_t", "SPw_s_t"]:
        r[f"{k} mean (N0 sd units)"] = round((g[k].mean() - base[k].mean()) / base[k].std(), 2)
        r[f"{k} sd ratio vs N0"] = round(g[k].std() / base[k].std(), 2)
    rows.append(r)
R = pd.DataFrame(rows).set_index("scenario")
R.to_csv(os.path.join(D, "..", "spacing_stat_spread.csv"))
pd.set_option("display.width", 250); print(R.to_string())

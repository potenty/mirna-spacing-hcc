"""Power (p <= 0.05, one-sided, B = 39) with Wilson 95% intervals, and Holm decisions for D3 + SPw_st."""
import glob, os
import numpy as np, pandas as pd
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(D, "sim9", "sim9_*.csv")))], ignore_index=True)
ORDER = ["Sp10_0.05", "Sp25_0.05", "Sp10_0.10", "Sp25_0.10", "Sp10_0.15", "Sp25_0.15", "Genes3", "Mixed"]
WHAT = {"Sp10_0.05": "10% of close pairs, mean 0.05 SD", "Sp25_0.05": "25% of close pairs, mean 0.05 SD",
        "Sp10_0.10": "10% of close pairs, mean 0.10 SD", "Sp25_0.10": "25% of close pairs, mean 0.10 SD",
        "Sp10_0.15": "10% of close pairs, mean 0.15 SD", "Sp25_0.15": "25% of close pairs, mean 0.15 SD",
        "Genes3": "all close pairs in 3 genes, mean 0.10 SD", "Mixed": "25% close + 5% far pairs, mean 0.10 SD"}


def w(k, n):
    p = k / n; z = 1.96; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return f"{k}/{n} = {p:.0%} [{max(0, c - h):.0%}-{min(1, c + h):.0%}]"


rows = []
for sc in [s for s in ORDER if s in set(df.scenario)]:
    g = df[df.scenario == sc]; n = len(g)
    pD, pS = g.p_D3.to_numpy(), g.p_SPw_st.to_numpy()
    mn = np.minimum(pD, pS)
    holmS = ((pS <= .025) | ((pD <= .025) & (pS <= .05))).sum()
    holmD = ((pD <= .025) | ((pS <= .025) & (pD <= .05))).sum()
    rows.append({"scenario": sc, "what": WHAT[sc], "datasets": n,
                 "planted close triplets (mean)": round(g.n_planted_close.mean(), 1),
                 "D3": w(int((pD <= .05).sum()), n), "SPw (v3.1)": w(int((g.p_SPw <= .05).sum()), n),
                 "SPw_st": w(int((pS <= .05).sum()), n), "SPw_gt (gene-level SE)": w(int((g.p_SPw_gt <= .05).sum()), n),
                 "SPw_st under Holm": w(int(holmS), n), "D3 under Holm": w(int(holmD), n),
                 "either under Holm": w(int((mn <= .025).sum()), n)})
R = pd.DataFrame(rows); R.to_csv(os.path.join(D, "sim9_power_summary.csv"), index=False)
pd.set_option("display.width", 400); pd.set_option("display.max_colwidth", 45)
print(R.to_string(index=False))

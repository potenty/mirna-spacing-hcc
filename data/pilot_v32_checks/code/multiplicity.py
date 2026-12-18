"""Check 3 (prompted by check 2): which two-test procedure keeps family-wise error <= 5% with the most power?

With B = 39, p-values move in steps of 1/40, so thresholds between 0.025 and 0.05 can't be resolved and Holm's
first-step power is understated. Here each dataset's p-value is instead approximated with B = infinity in mind:
p ~ Phi((obs - m0) / s0), where m0, s0 are the mean and SD of the OBSERVED statistic across the 100 independent
no-signal (N0) datasets of the audit (the marginal null; the permutation nulls are close to normal, skew |.| < 0.1).
Sanity check: with this approximation, unadjusted rejection at 0.05 is compared with the B = 39 permutation result.
Null scenarios: the audit's 100-dataset runs. Power scenarios: check 2 (30 datasets each).
"""
import glob, os
import numpy as np, pandas as pd
from scipy import stats
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
A = os.path.join(ROOT, "data", "pilot_v31_audit", "sim8"); C = os.path.join(ROOT, "data", "pilot_v32_checks")
s8 = pd.concat([pd.read_csv(os.path.join(A, f"sim8_{t}.csv")) for t in ["n0b", "c1", "c2", "c3", "c4", "thrb"]], ignore_index=True)
s8 = s8.rename(columns={"SPw_s_t": "SPw_st"})
s9 = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(C, "sim9", "sim9_*.csv")))], ignore_index=True)
n0 = s8[s8.scenario == "N0"]
m = {k: (n0[k].mean(), n0[k].std(ddof=1)) for k in ["D3", "SPw_st"]}
for df in (s8, s9):
    for k in ["D3", "SPw_st"]:
        df[f"q_{k}"] = stats.norm.cdf((df[k] - m[k][0]) / m[k][1])


def procs(pD, pS):
    """Return dict procedure -> (reject D3, reject SPw_st) arrays."""
    out = {}
    out["unadjusted 0.05 each"] = (pD <= .05, pS <= .05)
    mn = np.minimum(pD, pS)
    out["Holm (0.025, then 0.05)"] = ((pD <= .025) | ((pS <= .025) & (pD <= .05)), (pS <= .025) | ((pD <= .025) & (pS <= .05)))
    # weighted Holm: weights 0.2 (D3) / 0.8 (SPw_st): D3 at 0.01, SPw_st at 0.04; after one rejection the other at 0.05
    rD1, rS1 = pD <= .01, pS <= .04
    out["weighted Holm (D3 0.01, SPw_st 0.04)"] = (rD1 | (rS1 & (pD <= .05)), rS1 | (rD1 & (pS <= .05)))
    out["fixed sequence SPw_st -> D3"] = ((pS <= .05) & (pD <= .05), pS <= .05)
    out["fixed sequence D3 -> SPw_st"] = (pD <= .05, (pD <= .05) & (pS <= .05))
    return out


NULLS = ["N0", "Rep", "Sat", "Thr", "RepSites"]                  # H1 and H2 both null
H2NULL_H1TRUE = ["CoopUni", "CoopUniStrong", "CoopSites", "JointThrSites"]  # cooperation (or joint nonlinearity), not spacing
rows = []
lab = lambda r: f"{r.mean():.1%}"
# sanity: approximation vs permutation at 0.05
san = []
for sc, g in s9.groupby("scenario"):
    san.append({"scenario": sc, "SPw_st perm B=39": lab(g.p_SPw_st <= .05), "SPw_st normal approx": lab(g.q_SPw_st <= .05),
                "D3 perm B=39": lab(g.p_D3 <= .05), "D3 normal approx": lab(g.q_D3 <= .05)})
for sc in NULLS + ["CoopUniStrong", "CoopSites"]:
    g = s8[s8.scenario == sc].dropna(subset=["p_SPw_s_t_MP"])
    san.append({"scenario": sc + " (audit)", "SPw_st perm B=39": lab(g.p_SPw_s_t_MP <= .05), "SPw_st normal approx": lab(g.q_SPw_st <= .05),
                "D3 perm B=39": lab(g.p_D3_MP <= .05), "D3 normal approx": lab(g.q_D3 <= .05)})
S = pd.DataFrame(san)
for name, scs, src in [("family-wise error, no cooperation (5 scenarios, 500 datasets)", NULLS, s8),
                       ("false spacing claim, cooperation ignoring spacing (4 scenarios, 400)", H2NULL_H1TRUE, s8)]:
    g = src[src.scenario.isin(scs)]
    for p, (rD, rS) in procs(g.q_D3.to_numpy(), g.q_SPw_st.to_numpy()).items():
        rows.append({"measure": name, "procedure": p, "value": lab(rS if "spacing claim" in name else (rD | rS))})
for sc in ["Sp10_0.05", "Sp25_0.05", "Sp10_0.10", "Sp25_0.10", "Sp10_0.15", "Sp25_0.15", "Genes3", "Mixed"]:
    g = s9[s9.scenario == sc]
    for p, (rD, rS) in procs(g.q_D3.to_numpy(), g.q_SPw_st.to_numpy()).items():
        rows.append({"measure": f"power, SPw_st: {sc}", "procedure": p, "value": lab(rS)})
        rows.append({"measure": f"power, D3: {sc}", "procedure": p, "value": lab(rD)})
for sc in H2NULL_H1TRUE:
    g = s8[s8.scenario == sc]
    for p, (rD, rS) in procs(g.q_D3.to_numpy(), g.q_SPw_st.to_numpy()).items():
        rows.append({"measure": f"power, D3: {sc} (audit)", "procedure": p, "value": lab(rD)})
R = pd.DataFrame(rows).pivot(index="measure", columns="procedure", values="value")
R = R[["unadjusted 0.05 each", "Holm (0.025, then 0.05)", "weighted Holm (D3 0.01, SPw_st 0.04)", "fixed sequence SPw_st -> D3", "fixed sequence D3 -> SPw_st"]]
order = [i for i in R.index if i.startswith("family")] + [i for i in R.index if i.startswith("false")] + \
        sorted([i for i in R.index if i.startswith("power, SPw")]) + sorted([i for i in R.index if i.startswith("power, D3")])
R = R.loc[order]
R.to_csv(os.path.join(C, "multiplicity_comparison.csv")); S.to_csv(os.path.join(C, "multiplicity_approx_sanity.csv"), index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 70)
print("null reference (N0, 100 datasets):", {k: (round(a, 4), round(b, 4)) for k, (a, b) in m.items()})
print(S.to_string(index=False)); print(); print(R.to_string())

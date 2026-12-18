"""Summarise sim8: rejection rate (p <= 0.05, one-sided) with Wilson 95% intervals, per scenario and test.
Rates use only datasets on which that test was run (label tests: 100 per scenario; miRNA-permutation tests: first 30)."""
import glob, os
import numpy as np, pandas as pd
D = os.path.join(os.path.dirname(__file__), "..", "sim8")
fr = []
for f in sorted(glob.glob(os.path.join(D, "sim8_*.csv"))):
    x = pd.read_csv(f); x["batch"] = os.path.basename(f)[5:-4]; fr.append(x)
df = pd.concat(fr, ignore_index=True)
# N0/Thr were run twice on identical datasets (same seeds): 'n0'/'thr' with B=199 (no studentized stats), 'n0b'/'thrb' with B=39
for sc, a, b in [("N0", "n0", "n0b"), ("Thr", "thr", "thrb")]:
    A, Bb = df[df.batch == a].set_index("rep"), df[df.batch == b].set_index("rep")
    if len(Bb):
        assert np.allclose(A.loc[Bb.index, "D3"], Bb["D3"]), "datasets differ"
        for c in [c for c in A.columns if c.endswith("MP199")]:
            Bb[c] = A.loc[Bb.index, c]
        df = pd.concat([df[~df.batch.isin([a, b])], Bb.reset_index()], ignore_index=True)
# extension batches add miRNA-permutation results for reps 30-59 of the same datasets
ext = df[df.batch.str.startswith("ext")]
if len(ext):
    df = df[~df.batch.str.startswith("ext")].set_index(["scenario", "rep"])
    e = ext.set_index(["scenario", "rep"])
    assert np.allclose(df.loc[e.index, "D3"], e["D3"]), "extension datasets differ"
    for c in [c for c in e.columns if c.endswith("_MP")]:
        df.loc[e.index, c] = e[c]
    df = df.reset_index()
ORDER = ["N0", "Rep", "Sat", "Thr", "RepSites", "JointThrSites", "CoopUni", "CoopUniStrong", "CoopSites",
         "ProgNeg", "ProgNegClose", "CoopCloseWeak", "CoopClose2", "CoopClose3"]
TESTS = [("p_D3_MP", "D3, miRNA perm (plan)"), ("p_SPw_MP", "SPw, miRNA perm (plan)"),
         ("p_SPw_LP", "SPw, label perm"), ("p_SPw_s_SLP", "SPw site-stratified, label perm"),
         ("p_SPw_s_MP", "SPw site-stratified, miRNA perm"), ("p_SPw_t_MP", "SPw studentized, miRNA perm"),
         ("p_SPw_s_t_MP", "SPw site-strat. studentized, miRNA perm")]


def wilson(k, n):
    if n == 0: return np.nan, np.nan
    p = k / n; z = 1.96; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0, c - h), min(1, c + h)


rows = []
for sc in [s for s in ORDER if s in set(df.scenario)]:
    g = df[df.scenario == sc]; r = {"scenario": sc}
    for c, lab in TESTS:
        if c not in g: continue
        x = g[c].dropna(); k = int((x <= 0.05).sum()); n = len(x); lo, hi = wilson(k, n)
        r[lab] = f"{k}/{n} = {k / n:.0%} [{lo:.0%}-{hi:.0%}]" if n else ""
    rows.append(r)
out = pd.DataFrame(rows); out.to_csv(os.path.join(D, "..", "sim8_summary.csv"), index=False)
pd.set_option("display.width", 400); pd.set_option("display.max_colwidth", 30)
print(out.to_string(index=False))

# pooled over scenario groups
GROUPS = {"no cooperation (N0, Rep, Sat, Thr, RepSites)": ["N0", "Rep", "Sat", "Thr", "RepSites"],
          "spacing-independent cooperation (CoopUni, CoopUniStrong, CoopSites, JointThrSites)": ["CoopUni", "CoopUniStrong", "CoopSites", "JointThrSites"],
          "all H2-null except close-aligned programme (above + ProgNeg)": ["N0", "Rep", "Sat", "Thr", "RepSites", "CoopUni", "CoopUniStrong", "CoopSites", "JointThrSites", "ProgNeg"]}
pr = []
for name, scs in GROUPS.items():
    g = df[df.scenario.isin(scs)]; r = {"group": name}
    for c, lab in TESTS[1:]:
        x = g[c].dropna(); k = int((x <= 0.05).sum()); n = len(x); lo, hi = wilson(k, n)
        r[lab] = f"{k}/{n} = {k / n:.1%} [{lo:.1%}-{hi:.1%}]"
    pr.append(r)
P = pd.DataFrame(pr); P.to_csv(os.path.join(D, "..", "sim8_pooled_H2null.csv"), index=False)
print("\nPooled false-alarm rates for the spacing hypothesis (H2 null):"); print(P.T.to_string(header=False))

# 39 vs 199 permutations on identical datasets
print("\n39 vs 199 permutations (same datasets):")
for sc in ["N0", "Thr"]:
    g = df[df.scenario == sc]
    for k in ["D3", "SPw", "SPw_s"]:
        gg = g.dropna(subset=[f"p_{k}_MP199"]); a, b = gg[f"p_{k}_MP"], gg[f"p_{k}_MP199"]
        if len(b):
            print(f"  {sc} {k}: reject B=39 {int((a <= .05).sum())}/{len(a)}, B=199 {int((b <= .05).sum())}/{len(b)}; "
                  f"strict p<0.05 at B=39 {int((a < .05).sum())}/{len(a)}; corr(p39,p199)={np.corrcoef(a, b)[0, 1]:.2f}")

# hierarchical / multiplicity, on datasets with both miRNA-perm D3 and the chosen SPw test
print("\nJoint decisions (datasets with miRNA-permutation results: 30, or 60 where extended), D3 + SPw studentized site-stratified:")
jr = []
for sc in [s for s in ORDER if s in set(df.scenario)]:
    g = df[(df.scenario == sc)].dropna(subset=["p_D3_MP", "p_SPw_s_t_MP"])
    if not len(g): continue
    d, s = g.p_D3_MP, g.p_SPw_s_t_MP; n = len(g)
    mn, mx = np.minimum(d, s), np.maximum(d, s)
    holm = (mn <= .025); holm_both = holm & (mx <= .05)
    seq_d = (d <= .05); seq_ds = seq_d & (s <= .05)
    jr.append(dict(scenario=sc, n=n, any_rejection_unadjusted=f"{int(((d <= .05) | (s <= .05)).sum())}/{n}",
                   any_rejection_holm=f"{int(holm.sum())}/{n}",
                   SPw_rejected_unadjusted=f"{int((s <= .05).sum())}/{n}",
                   SPw_rejected_holm=f"{int(((s <= .025) | ((d <= .025) & (s <= .05))).sum())}/{n}",
                   SPw_rejected_after_D3_gate=f"{int(seq_ds.sum())}/{n}",
                   D3_rejected_holm=f"{int(((d <= .025) | ((s <= .025) & (d <= .05))).sum())}/{n}"))
J = pd.DataFrame(jr); J.to_csv(os.path.join(D, "..", "sim8_joint_decisions.csv"), index=False)
print(J.to_string(index=False))

"""Pre-lock check: parameters stated in addendum R1 against the code and data."""
import inspect, os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import numpy as np, pandas as pd
import replicate_gse22058 as RS, gse22058_engine as R, pilot_v32_engine as V
add = open(RS.ADDENDUM, encoding="utf-8").read(); src = inspect.getsource(RS)
res = []
def check(n, ok, d=""): res.append((n, bool(ok), d))
check("addendum path in run and lock scripts", "ADDENDUM_R1_GSE22058_2026-11-23.md" in open("lock_addendum_gse22058.py").read() and RS.ADDENDUM.endswith("ADDENDUM_R1_GSE22058_2026-11-23.md"))
check("999 permutations, seed 20261123", RS.N_PERM == 999 and RS.SEED == 20261123 and "seed **20261123**" in add and "999 within-batch" in add)
check("placebo/fake seeds 20261029/20261031", R.SEED_CONTROLS == 20261029 and R.SEED_FAKES == 20261031 and "20261029" in add and "20261031" in add)
check("primary alpha 0.05, candidate alpha 0.0167", RS.ALPHA == 0.05 and abs(RS.ALPHA_CAND - 0.05 / 3) < 1e-12 and "p ≤ 0.0167" in add and "**p ≤ 0.05**" in add)
check("candidates match addendum", all(g in add for g, _, _ in RS.CANDIDATES) and [g for g, _, _ in RS.CANDIDATES] == ["TET2", "GRHL1", "FOXP1"])
check("one-sided p counts ties against", "np.asarray(null) <= obs" in src)
check("decision rows: p<=0.05 -> 1; z<0 -> 2; else 3", "row = 1 if pS <= ALPHA else (2 if zS < 0 else 3)" in src)
check("refuses without lock / after change / to overwrite", "not locked" in src and "changed after locking" in src and "refusing to overwrite" in src)
dt, dg = R.load(); st = R.build(dt, dg)
smp = pd.read_csv(os.path.join(R.PREP, "gse_samples.csv"))
nums = [("96 tumours", len(smp) == 96 and "96 patients" in add),
        ("batches S2 21, S3 38, S4 28, S5 9", smp.batch.value_counts().to_dict() == {"S3": 38, "S4": 28, "S2": 21, "S5": 9}),
        ("185 mature miRNAs", dg["mi"].shape[0] == 185 and "185 mature miRNAs" in add),
        ("9,531 genes", dg["mr"].shape[0] == 9531 and "9,531" in add),
        ("2,623 measurable, 22 excluded, 2,601 triplets", st.info["measurable_in_gse"] == 2623 and st.info["excl_r_gse"] == 22 and st.info["triplets"] == 2601),
        ("1,563 pairs, 287 genes, 92 miRNAs", st.info["pairs"] == 1563 and st.info["genes"] == 287 and st.info["mirnas"] == 92),
        ("close 143, far 2,055", int(st.close.sum()) == 143 and int(st.far.sum()) == 2055 and "close 143, far 2,055" in add),
        ("32 cells, 27 genes, 117 close", len(st.cells) == 32 and len({g for g, _, _ in st.cells}) == 27 and sum(len(c) for _, c, _ in st.cells) == 117)]
for n, ok in nums:
    check(n, ok)
check("leave-TET2-out in code and addendum", "TET2" in RS.LOO and "**SPw_st without TET2,**" in add)
check("multiplicity families stated; candidate family Bonferroni 0.05/3", "1. Primary (confirmatory)" in add and "2. Candidate checks (secondary)" in add and "α = 0.05/3 = 0.0167" in add)
check("positive result worded as independent support, not replication", "Independent support for the suggestive TCGA association" in add
      and "not** as replication of an established discovery" in add and "INDEPENDENT SUPPORT for the suggestive TCGA association" in src
      and "REPLICATED" not in src)
check("D3 labelled descriptive in output", "NOT A TEST  D3" in src)
for t in ["10–17%", "93% [79–98]", "9/90 = 10% [5–18]", "5/90 = 6% [2–12]"]:
    check(f"power / caveat figure kept: {t}", t in add)
w = max(len(n) for n, _, _ in res)
for n, ok, d in res:
    print(f"{'PASS' if ok else 'FAIL'}  {n:<{w}}  {d}")
print(f"\n{sum(o for _, o, _ in res)}/{len(res)} checks passed"); sys.exit(0 if all(o for _, o, _ in res) else 1)

"""Pre-lock consistency check: every parameter stated in plan v3.2 against the code and data it describes."""
import inspect, os, re, sys
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
import pilot_v31_engine as V31, pilot_v32_engine as V, pilot_interaction_v32 as R
plan = open(R.PLAN, encoding="utf-8").read()
src = inspect.getsource(R)
res = []
def check(name, ok, detail=""):
    res.append((name, bool(ok), detail))

check("plan path used by run and lock scripts", R.PLAN.endswith("PILOT_PLAN_v3.2_2026-11-22.md") and R.PLAN.replace(os.sep, "/") in open("lock_plan_v32.py").read().replace('os.path.join("data", "pilot_v32", ', "data/pilot_v32/").replace('")', "").replace('"', ""), R.PLAN)
check("999 permutations", R.N_PERM == 999 and "999 permutations" in plan)
check("permutation seed 20261122", R.SEED == 20261122 and "seed 20261122" in plan)
check("placebo seed 20261029 / fake-pair seed 20261031", V31.SEED_CONTROLS == 20261029 and V31.SEED_FAKES == 20261031 and "20261029" in plan and "20261031" in plan)
check("alpha 0.05", R.ALPHA == 0.05)
check("close 13-35 nt, far > 100 nt", V.CLOSE == (13, 35) and V.FAR_MIN == 101 and "13–35 nt" in plan and "more than 100 nt" in plan)
check("site-count bins 2 / 3 / >=4", V.SITE_BIN_CAP == 4 and "2 / 3 / ≥4" in plan)
check("leave-one-gene-out genes", V.LOO_GENES == ["PTEN", "BCL2L11", "SOCS1"] and all(g in plan for g in V.LOO_GENES))
check("source-site pooling < 5 tumours", R.MIN_SITE == 5 and "fewer than 5 tumors" in plan)
check("one-sided p uses <= (ties count against)", "np.asarray(null) <= obs" in src)
check("decisions use adjusted p <= alpha; no strict '< 0.05' rule", "<= ALPHA" in src and "< 0.05" not in src and "<0.05" not in src)
check("Holm: (0.03, 0.04) -> neither; (0.01, 0.04) -> both; (0.02, 0.2) -> first only",
      list(V.holm(0.03, 0.04) <= 0.05) == [False, False] and list(V.holm(0.01, 0.04) <= 0.05) == [True, True]
      and list(V.holm(0.02, 0.2) <= 0.05) == [True, False])
check("plan states Holm thresholds 0.025 then 0.05", "p ≤ 0.025" in plan and "p ≤ 0.05" in plan)
check("decision box removed; Holm decision recorded", "DECISION FOR THE AUTHOR" not in plan and "standard Holm" in plan)
pro = {"proliferation": ["MKI67", "TOP2A", "CCNB1", "MCM2"], "hepatocyte_differentiation": ["ALB", "APOA1", "CYP3A4", "TF", "HP"]}
check("programme genes match plan", V.PROGRAMS == pro and all(g in plan for v in pro.values() for g in v))
check("composition markers in plan (CD68 noted as absent)", all(g in plan for v in V.E.MARKERS.values() for g in v))
d = V.E.load(); tum = d["tum"]
fl = (tum["mirna_qc_flag"].astype(str).str.lower().isin(["true", "1"]) | tum["mrna_qc_flag"].astype(str).str.lower().isin(["true", "1"])).sum()
check("367 tumours, 13 QC-flagged", len(tum) == 367 and fl == 13 and "367" in plan and "13 QC-flagged" in plan, f"{len(tum)} / {fl}")
names = set(d["gfeat"][d["gfeat"].index.isin(d["mr"].index)].gene_name)
check("CD68 and BIRC5 absent from data (as plan says)", "CD68" not in names and "BIRC5" not in names)
st = V.build(d); V.setup_spacing(st, pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet")))
nums = {"triplets": (st.info["triplets"], "2,779"), "pairs": (st.info["pairs"], "1,637"), "genes": (st.info["genes"], "306"),
        "miRNAs": (st.info["mirnas"], "93"), "close": (int(st.close.sum()), "155"), "close genes": (len(set(st.trip_gene[st.close])), "47"),
        "far": (int(st.far.sum()), "2,192"), "other": (int((~st.close & ~st.far).sum()), "432"), "cells": (len(st.cells), "36"),
        "cell genes": (len({g for g, _, _ in st.cells}), "31"), "close used": (sum(len(c) for _, c, _ in st.cells), "127")}
for k, (val, txt) in nums.items():
    check(f"{k} = {txt}", str(val) == txt.replace(",", "") and txt in plan, str(val))
sites = pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet"))
check("111,546 sites, 501 non-conserved", len(sites) == 111546 and int((~sites.conserved.astype(bool)).sum()) == 501)
sens = ["S0", "S1", "S1b", "S2", "S4", "S5", "S6", "S7", "S8"]
check("sensitivity labels in plan and script", all(f"**{s}:**" in plan for s in sens) and all(re.search(rf'"{s} ', src) for s in sens), "")
outs = ["pilot_log.txt", "triplet_did.csv", "gene_spacing_contrasts.csv", "candidate_triplets.csv", "candidate_pairs.csv",
        "permutation_null.csv", "sensitivity_summary.csv", "versions.txt"]
check("output files named in plan are written by script", all(o in plan and o in src for o in outs))
check("real run refuses without lock / after change / to overwrite", "not locked" in src and "changed after locking" in src and "refusing to overwrite" in src)
for t in ["38% [27–49%]", "13% [5–30%]", "1.18", "77% [59–88]", "17% / 33% / 60%", "3.8%", "26/480 = 5.4%"]:
    check(f"limitation / power figure kept: {t}", t in plan)
w = max(len(n) for n, _, _ in res)
for n, ok, det in res:
    print(f"{'PASS' if ok else 'FAIL'}  {n:<{w}}  {det}")
print(f"\n{sum(ok for _, ok, _ in res)}/{len(res)} checks passed")
sys.exit(0 if all(ok for _, ok, _ in res) else 1)

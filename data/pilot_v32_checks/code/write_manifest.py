"""Write data/pilot_v32/reproducibility_manifest.txt: SHA-256 of every script and input file, seeds, software."""
import hashlib, os, platform, sys
import numpy as np, pandas as pd, scipy
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
os.chdir(ROOT)
h = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
code = ["pilot_v2_engine.py", "pilot_v3_engine.py", "pilot_v31_engine.py", "pilot_v32_engine.py",
        "pilot_interaction_v32.py", "lock_plan_v32.py"]
inputs = ["data/qc_plate_audit/sample_metadata.csv", "data/normalized/tcga_mirna_log2tmmcpm.parquet",
          "data/normalized/tcga_mrna_log2tmmcpm.parquet", "data/normalized/tcga_mirna_features.csv",
          "data/normalized/tcga_mrna_features.csv", "data/mapping/probe_eligibility.csv", "data/mapping/mature.fa",
          "data/targets/target_evidence.parquet", "data/targets/mirtarbase_human.csv", "data/targets/targetscan_sites.parquet"]
L = [f"Reproducibility manifest for pilot v3.2, written {pd.Timestamp.now().isoformat(timespec='seconds')}",
     f"plan: data/pilot_v32/PILOT_PLAN_v3.2_2026-11-22.md  sha256 {h('data/pilot_v32/PILOT_PLAN_v3.2_2026-11-22.md')}", "", "code:"]
L += [f"  {p}  sha256 {h(p)}" for p in code] + ["", "inputs:"] + [f"  {p}  sha256 {h(p)}  ({os.path.getsize(p):,} bytes)" for p in inputs]
L += ["", "seeds: placebos 20261029; fake pairs 20261031; permutations 20261122; synthetic modes plate shuffle 7, planting 8",
      "permutations: 999; alpha 0.05 (Holm across D3 and SPw_st)", "",
      f"software: python {sys.version.split()[0]}; numpy {np.__version__}; pandas {pd.__version__}; scipy {scipy.__version__}; {platform.platform()}",
      "", "check: rerunning --simulate null with the final script reproduced data/pilot_v32_results_SIMULATED_null exactly",
      "       (data/pilot_v32_checks/reproducibility_rerun_null/); plan-vs-code check 40/40 (data/pilot_v32_checks/plan_vs_code_check.txt)"]
open("data/pilot_v32/reproducibility_manifest.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))

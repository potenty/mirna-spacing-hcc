"""
Pilot v3: double-controlled (difference-in-differences) test of miRNA-miRNA cooperation, TCGA-LIHC tumours.
Implements data/pilot_v3/PILOT_PLAN_v3_2026-10-28.md. v1 and v2 files are kept unchanged.

    python pilot_interaction_v3.py --simulate   # pipeline test on within-plate-shuffled data + planted signal
    python pilot_interaction_v3.py              # real pilot; requires data/pilot_v3/plan_v3_lock.txt

Controls (seed 20261029) and fake pairs (seed 20261031) are drawn exactly as in the validation simulations.
Reads existing files only. Writes data/pilot_v3_results/ (or data/pilot_v3_results_SIMULATED/).
"""
import argparse
import hashlib
import os
import platform
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v3_engine as E3  # noqa: E402

E = E3.E
PLAN = os.path.join("data", "pilot_v3", "PILOT_PLAN_v3_2026-10-28.md")
LOCK = os.path.join("data", "pilot_v3", "plan_v3_lock.txt")
SEED = 20261028
N_PERM = 200
MIN_SITE = 5
_log = None


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t, flush=True)
    if _log:
        _log.write(t + "\n")
        _log.flush()


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def permuted(tum, mr, rng):
    perm = E.plate_permutation(tum, rng)
    M = mr.iloc[:, perm].astype("float64")
    M.columns = mr.columns
    t2 = tum.copy()
    t2["mrna_library"] = tum["mrna_library"].to_numpy()[perm]
    return M, t2


def main():
    global _log
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--perms", type=int, default=N_PERM)
    args = ap.parse_args()
    out_dir = os.path.join("data", "pilot_v3_results_SIMULATED" if args.simulate else "pilot_v3_results")
    if not args.simulate:
        if not (os.path.exists(PLAN) and os.path.exists(LOCK)):
            sys.exit("Plan v3 not locked. Run: python lock_plan_v3.py")
        if sha256(PLAN) not in open(LOCK, encoding="utf-8").read():
            sys.exit("Plan v3 changed after locking. Log a deviation and re-lock before running.")
    if os.path.exists(out_dir) and os.listdir(out_dir):
        sys.exit(f"{out_dir} already has results; refusing to overwrite. Rename or move it first.")
    os.makedirs(out_dir, exist_ok=True)
    _log = open(os.path.join(out_dir, "pilot_log.txt"), "w", encoding="utf-8")
    rng = np.random.default_rng(SEED)
    say(f"Pilot v3 run {pd.Timestamp.now().isoformat(timespec='seconds')}  mode={'SIMULATED' if args.simulate else 'REAL'}")
    if os.path.exists(PLAN):
        say(f"plan: {PLAN}  sha256={sha256(PLAN)}")

    d = E.load()
    tum, mi, mr = d["tum"], d["mi"], d["mr"]
    header("1. CANDIDATE SET, CONTROLS AND FAKE PAIRS (fixed; no outcome data used)")
    T, A, S, info = E.candidate_set(d, "A2")
    for k, v in info.items():
        say(f"  {k}: {v}")
    Zmi = {m: E.zs(mi.loc[m].to_numpy(float)) for m in S}
    if args.simulate:
        say("  *** SIMULATION MODE: gene expression is SYNTHETIC (within-plate shuffled + planted signal) ***")
        mr0 = mr
        mr, tum = permuted(tum, mr, np.random.default_rng(7))
        regA = A[A.gene_id.isin(set(T.gene_id))].groupby("gene_id")["mimat"].apply(list)
        for g, ms in regA.items():
            mr.loc[g] = mr.loc[g].to_numpy() - 0.20 * mr0.loc[g].std() * np.sum([Zmi[m] for m in ms], axis=0)
        pl = T.sample(frac=0.05, random_state=7)
        for x in pl.itertuples():
            mr.loc[x.gene_id] = mr.loc[x.gene_id].to_numpy() - 0.2 * mr0.loc[x.gene_id].std() * Zmi[x.mirna_a] * Zmi[x.mirna_b]
        say(f"  planted: repression 0.20 SD per validated miRNA on every target; cooperation 0.2 SD in {len(pl)} triplets")
    anyt = d["ev"][d["ev"]["tier_C_any_prediction_or_validation"].fillna(False).astype(bool)] \
        .groupby("mimat")["gene_id"].apply(set).to_dict()
    jobs = E.build_jobs(T, anyt, mr, np.random.default_rng(20261029))
    fakes = E3.choose_fake_pairs(jobs, S, mi, d["seq"], E3.targets_AB(d["ev"]), None, np.random.default_rng(20261031))
    say(f"  matched controls per target gene: 5 (seed 20261029); fake pairs per real pair: "
        f"{pd.Series([len(f) for f in fakes]).value_counts().to_dict()} (seed 20261031)")
    cov = E.covariates(tum)

    header("2. PRIMARY ENDPOINT D3 (difference-in-differences)")
    R = E3.did_all(jobs, fakes, Zmi, mr, cov)
    D3 = float(R.did.mean())
    say(f"  D3 = {D3:.4f} over {len(R):,} triplets")
    say(f"  components (descriptive): target real-pair t {R.t_true_target.mean():.3f}; target fake-pair t "
        f"{R.t_fake_target.mean():.3f}; placebo real-pair t {R.t_true_ctrl.mean():.3f}; placebo fake-pair t {R.t_fake_ctrl.mean():.3f}")
    R.join(T).to_csv(os.path.join(out_dir, "triplet_components.csv"))

    header(f"3. WITHIN-PLATE PERMUTATION NULL ({args.perms} permutations)")
    null = []
    for b in range(args.perms):
        M, t2 = permuted(tum, mr, rng)
        null.append(float(E3.did_all(jobs, fakes, Zmi, M, E.covariates(t2)).did.mean()))
        if (b + 1) % 20 == 0:
            say(f"  {b + 1}/{args.perms}")
    null = np.array(null)
    p = (1 + np.sum(null <= D3)) / (1 + len(null))  # one-sided: cooperation = more negative D3
    z = (D3 - null.mean()) / null.std(ddof=1)
    verdict = ("EVIDENCE OF COOPERATIVE" if p < 0.05 else "NO DETECTABLE COOPERATIVE") + " target-specific interaction"
    say(f"  null mean {null.mean():.4f}, SD {null.std(ddof=1):.4f}; z = {z:.2f}; one-sided p (cooperative direction) = {p:.4f}")
    if z > 1.96:
        say("  note: D3 lies on the non-cooperative side. Validation showed strong repression can push D3 that way,"
            " so this is NOT interpreted as evidence of redundancy (plan section 7).")
    say(f"  -> {verdict.upper()}")
    pd.DataFrame({"D3_null": null}).to_csv(os.path.join(out_dir, "permutation_null.csv"), index=False)

    header("4. PRE-SPECIFIED SENSITIVITY ANALYSES (descriptive: z against the primary null)")
    g = d["gfeat"]
    sym = g[g.index.isin(mr.index)].reset_index().set_index("gene_name")["gene_id"]
    comp = np.column_stack([E.zs(mr.loc[[sym[s] for s in v if s in sym.index]].to_numpy(float).T).mean(axis=1)
                            for v in E.MARKERS.values()])
    flagged = (tum["mirna_qc_flag"].astype(str).str.lower().isin(["true", "1"]) |
               tum["mrna_qc_flag"].astype(str).str.lower().isin(["true", "1"])).to_numpy()
    keep = ~flagged
    site_c = tum["site"].where(tum["site"].map(tum["site"].value_counts()) >= MIN_SITE, "other")
    site = pd.get_dummies(site_c, drop_first=True, dtype=float).to_numpy()
    topgene = T.gene_id.value_counts().index[0]
    rows = []
    for name, (Z, M, cv, drop) in {
        "S1_plus_composition_scores": (Zmi, mr, E.covariates(tum, comp), None),
        "S2_exclude_QC_flagged": ({m: E.zs(Zmi[m][keep]) for m in Zmi}, mr.loc[:, keep],
                                  E.covariates(tum[keep].reset_index(drop=True)), None),
        "S4_without_most_frequent_gene": (Zmi, mr, cov, topgene),
        "S5_plus_site": (Zmi, mr, E.covariates(tum, site), None),
    }.items():
        Rs = E3.did_all(jobs, fakes, Z, M, cv)
        if drop is not None:
            Rs = Rs[T.loc[Rs.index, "gene_id"].to_numpy() != drop]
        Ds = float(Rs.did.mean())
        say(f"  {name}: n={M.shape[1]} triplets={len(Rs):,} D3={Ds:.4f} (z {(Ds - null.mean()) / null.std(ddof=1):.2f})")
        rows.append({"analysis": name, "n_samples": M.shape[1], "triplets": len(Rs), "D3": Ds,
                     "z_vs_primary_null": (Ds - null.mean()) / null.std(ddof=1)})
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "sensitivity_summary.csv"), index=False)

    header("SUMMARY")
    say(f"  D3 = {D3:.4f}; one-sided permutation p = {p:.4f}; z = {z:.2f} -> {verdict}")
    with open(os.path.join(out_dir, "versions.txt"), "w") as f:
        for k, v in {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                     "pandas": pd.__version__, "seed": SEED, "permutations": args.perms, "k_fake": E3.K_FAKE, "degree": E3.DEGREE}.items():
            f.write(f"{k}: {v}\n")
    say(f"\nOutputs in {out_dir}")
    _log.close()


if __name__ == "__main__":
    main()

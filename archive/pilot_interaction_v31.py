"""
Pilot v3.1: double-controlled test of miRNA-miRNA cooperation in TCGA-LIHC tumours, with a binding-site
spacing test. Implements data/pilot_v31/PILOT_PLAN_v3.1_2026-11-19.md. Earlier versions are kept unchanged.

    python pilot_interaction_v31.py --simulate   # pipeline test on within-plate-shuffled data + planted signal
    python pilot_interaction_v31.py              # real pilot; requires data/pilot_v31/plan_v31_lock.txt

Reads existing files only. Writes data/pilot_v31_results/ (or data/pilot_v31_results_SIMULATED/).
"""
import argparse
import hashlib
import os
import platform
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v31_engine as V  # noqa: E402

E = V.E
PLAN = os.path.join("data", "pilot_v31", "PILOT_PLAN_v3.1_2026-11-19.md")
LOCK = os.path.join("data", "pilot_v31", "plan_v31_lock.txt")
SEED = 20261120
N_PERM = 999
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


def one_sided(obs, null):
    return (1 + np.sum(np.asarray(null) <= obs)) / (1 + len(null))


def main():
    global _log
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--perms", type=int, default=N_PERM)
    args = ap.parse_args()
    out_dir = os.path.join("data", "pilot_v31_results_SIMULATED" if args.simulate else "pilot_v31_results")
    if not args.simulate:
        if not (os.path.exists(PLAN) and os.path.exists(LOCK)):
            sys.exit("Plan v3.1 not locked. Run: python lock_plan_v31.py")
        if sha256(PLAN) not in open(LOCK, encoding="utf-8").read():
            sys.exit("Plan v3.1 changed after locking. Log a deviation and re-lock before running.")
    if os.path.exists(out_dir) and os.listdir(out_dir):
        sys.exit(f"{out_dir} already has results; refusing to overwrite. Rename or move it first.")
    os.makedirs(out_dir, exist_ok=True)
    _log = open(os.path.join(out_dir, "pilot_log.txt"), "w", encoding="utf-8")
    rng = np.random.default_rng(SEED)
    say(f"Pilot v3.1 run {pd.Timestamp.now().isoformat(timespec='seconds')}  mode={'SIMULATED' if args.simulate else 'REAL'}")
    if os.path.exists(PLAN):
        say(f"plan: {PLAN}  sha256={sha256(PLAN)}")

    d = E.load()
    tum, mi, mr = d["tum"], d["mi"], d["mr"]
    header("1. CANDIDATE SET, PLACEBOS, FAKE PAIRS, SPACING (fixed; no outcome data used)")
    st = V.build(d)
    for k, v in st.info.items():
        say(f"  {k}: {v}")
    st.spacing(pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet")))
    say(f"  fake pairs per real pair: {pd.Series(st.n_fake).value_counts().to_dict()}")
    say(f"  spacing classes: close (13-35 nt) = {int(st.close.sum())} triplets on "
        f"{len(set(st.trip_gene[st.close]))} genes; far (>100 nt) = {int(st.far.sum())}; other = "
        f"{int((~st.close & ~st.far).sum())}; genes with both close and far (within-gene test): {len(st.spw_groups)}")
    Zm = np.array([E.zs(mi.loc[m].to_numpy(float)) for m in st.mirs])
    M = mr.loc[st.genes].astype(float)
    tt = tum.copy()
    if args.simulate:
        say("  *** SIMULATION MODE: gene expression is SYNTHETIC (within-plate shuffled + planted signal) ***")
        perm = E.plate_permutation(tum, np.random.default_rng(7))
        M = M.iloc[:, perm]
        M.columns = mr.columns
        tt["mrna_library"] = tum["mrna_library"].to_numpy()[perm]
        sd = M.std(axis=1)
        regA = st.A[st.A.gene_id.isin(set(st.T.gene_id))].groupby("gene_id")["mimat"].apply(list)
        for g, ms in regA.items():
            M.loc[g] = M.loc[g].to_numpy() - 0.20 * sd[g] * np.sum([Zm[st.midx[m]] for m in ms], axis=0)
        close_idx = st.trip_idx[st.close]
        pl = np.random.default_rng(8).choice(close_idx, int(0.4 * len(close_idx)), replace=False)
        for i in pl:
            x = st.T.loc[i]
            M.loc[x.gene_id] = M.loc[x.gene_id].to_numpy() - 0.30 * sd[x.gene_id] * Zm[st.midx[x.mirna_a]] * Zm[st.midx[x.mirna_b]]
        say(f"  planted: repression 0.20 SD per validated miRNA on every target; cooperation 0.30 SD in {len(pl)} close-site triplets")
    Yz = V.zrows(M.to_numpy())
    cov = E.covariates(tt)

    header("2. OBSERVED STATISTICS")
    v = V.did_vector(st, Yz, Zm, cov)
    obs = V.stats_from(st, v)
    comp = pd.DataFrame({"t_idx": st.trip_idx, "gene_id": st.trip_gene, "did": v, "site_distance_nt": st.dist,
                         "close": st.close, "far": st.far}).merge(st.T, left_on="t_idx", right_index=True,
                                                                     suffixes=("", "_T"))
    comp["symbol"] = comp.gene_id.map(d["gfeat"]["gene_name"])
    comp["name_a"], comp["name_b"] = comp.mirna_a.map(d["feats"]["name"]), comp.mirna_b.map(d["feats"]["name"])
    comp.to_csv(os.path.join(out_dir, "triplet_did.csv"), index=False)
    for k, val in obs.items():
        say(f"  {k} = {val:.4f}")
    say(f"  mean DiD: close {v[st.close].mean():.4f}; far {v[st.far].mean():.4f} "
        "(pooled SP is descriptive only: it is biased by gene composition under repression)")

    header(f"3. WITHIN-PLATE PERMUTATION NULL ({args.perms} permutations)")
    null = {k: [] for k in obs}
    for b in range(args.perms):
        Zb, tb = V.permuted_inputs(tt, Zm, rng)
        s = V.stats_from(st, V.did_vector(st, Yz, Zb, E.covariates(tb)))
        for k in obs:
            null[k].append(s[k])
        if (b + 1) % 100 == 0:
            say(f"  {b + 1}/{args.perms}")
    null = {k: np.array(x) for k, x in null.items()}
    pd.DataFrame(null).to_csv(os.path.join(out_dir, "permutation_null.csv"), index=False)
    res = {}
    for k in obs:
        p = one_sided(obs[k], null[k])
        z = (obs[k] - null[k].mean()) / null[k].std(ddof=1)
        res[k] = (p, z)
        say(f"  {k}: observed {obs[k]:.4f}; null mean {null[k].mean():.4f}, SD {null[k].std(ddof=1):.4f}; "
            f"z = {z:.2f}; one-sided p (cooperative direction) = {p:.4f}")

    header("4. PRE-SPECIFIED SENSITIVITY ANALYSES (descriptive; z against the primary null)")
    g = d["gfeat"]
    sym2id = g[g.index.isin(mr.index)].reset_index().set_index("gene_name")["gene_id"]
    Mfull = mr if not args.simulate else None
    base = Mfull if Mfull is not None else M
    def marker_scores(groups):
        cols = []
        for genes in groups.values():
            ids = [sym2id[s] for s in genes if s in sym2id.index and sym2id[s] in base.index]
            cols.append(E.zs(base.loc[ids].to_numpy(float).T).mean(axis=1))
        return np.column_stack(cols)
    comp_cols = marker_scores(E.MARKERS) if Mfull is not None else None
    prog_cols = marker_scores(V.PROGRAMS) if Mfull is not None else None
    flagged = (tum["mirna_qc_flag"].astype(str).str.lower().isin(["true", "1"]) |
               tum["mrna_qc_flag"].astype(str).str.lower().isin(["true", "1"])).to_numpy()
    keep = ~flagged
    site_c = tum["site"].where(tum["site"].map(tum["site"].value_counts()) >= MIN_SITE, "other")
    site = pd.get_dummies(site_c, drop_first=True, dtype=float).to_numpy()
    topgene = pd.Series(st.trip_gene).value_counts().index[0]
    analyses = {}
    if comp_cols is not None:
        analyses["S1_plus_composition_scores"] = (Yz, Zm, E.covariates(tt, comp_cols), None)
        analyses["S1b_plus_programme_scores"] = (Yz, Zm, E.covariates(tt, prog_cols), None)
    else:
        say("  (simulate mode: marker-score sensitivities skipped, markers would come from synthetic data)")
    analyses["S2_exclude_QC_flagged"] = (V.zrows(M.to_numpy()[:, keep]), V.zrows(Zm[:, keep]),
                                         E.covariates(tt[keep].reset_index(drop=True)), None)
    analyses["S4_without_most_frequent_gene"] = (Yz, Zm, cov, topgene)
    analyses["S5_plus_site"] = (Yz, Zm, E.covariates(tt, site), None)
    rows = [{"analysis": "S0_gene_weighted_D3", "statistic": obs["D3_gene_weighted"],
             "z_vs_its_own_null": res["D3_gene_weighted"][1], "one_sided_p": res["D3_gene_weighted"][0]}]
    say(f"  S0_gene_weighted_D3: {obs['D3_gene_weighted']:.4f} (z {res['D3_gene_weighted'][1]:.2f}, p {res['D3_gene_weighted'][0]:.4f})")
    for name, (Y, Z, cv, drop) in analyses.items():
        vs = V.did_vector(st, Y, Z, cv)
        mask = np.ones(len(vs), bool) if drop is None else (st.trip_gene != drop)
        D = vs[mask].mean()
        spw = np.mean([vs[c].mean() - vs[f].mean() for c, f in st.spw_groups
                       if drop is None or st.trip_gene[c[0]] != drop])
        zD = (D - null["D3"].mean()) / null["D3"].std(ddof=1)
        zS = (spw - null["SPw"].mean()) / null["SPw"].std(ddof=1)
        say(f"  {name}: D3 {D:.4f} (z {zD:.2f}); SPw {spw:.4f} (z {zS:.2f})")
        rows.append({"analysis": name, "statistic": D, "z_vs_its_own_null": zD, "one_sided_p": np.nan,
                     "SPw": spw, "SPw_z": zS})
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "sensitivity_summary.csv"), index=False)
    say(f"  (S4 removed gene {d['gfeat']['gene_name'].get(topgene, topgene)})")

    header("SUMMARY")
    pD, zD = res["D3"]
    pS, zS = res["SPw"]
    say(f"  PRIMARY  D3 = {obs['D3']:.4f}; z = {zD:.2f}; one-sided p = {pD:.4f} -> "
        f"{'pair-specific association CONSISTENT WITH COOPERATION' if pD < 0.05 else 'no detectable pair-specific cooperative association'}")
    say(f"  SPACING  SPw (within gene) = {obs['SPw']:.4f}; z = {zS:.2f}; one-sided p = {pS:.4f} -> "
        f"{'stronger effect at close sites (13-35 nt), as cooperation predicts' if pS < 0.05 else 'no detectable spacing dependence'}")
    if zD > 1.96:
        say("  note: D3 lies on the non-cooperative side; not interpreted (plan section 7).")
    with open(os.path.join(out_dir, "versions.txt"), "w") as f:
        for k, val in {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                       "pandas": pd.__version__, "seed": SEED, "permutations": args.perms,
                       "close_nt": V.CLOSE, "far_min_nt": V.FAR_MIN}.items():
            f.write(f"{k}: {val}\n")
    say(f"\nOutputs in {out_dir}")
    _log.close()


if __name__ == "__main__":
    main()

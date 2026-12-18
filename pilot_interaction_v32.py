"""
Pilot v3.2: double-controlled test of miRNA-miRNA cooperation in TCGA-LIHC tumours, with the corrected binding-site
spacing test (SPw_st) and Holm correction across the two hypotheses. Implements
data/pilot_v32/PILOT_PLAN_v3.2_2026-11-22.md. Earlier versions (v1-v3.1) are kept unchanged.

    python pilot_interaction_v32.py --simulate null   # synthetic test: repression only, no cooperation
    python pilot_interaction_v32.py --simulate coop   # synthetic test: sparse, heterogeneous close-site cooperation
    python pilot_interaction_v32.py --simulate strong # synthetic test: strong close-site cooperation (pipeline check)
    python pilot_interaction_v32.py                   # real pilot; requires data/pilot_v32/plan_v32_lock.txt

Reads existing files only. Writes data/pilot_v32_results/ (or data/pilot_v32_results_SIMULATED_<mode>/) and never
overwrites an existing results folder.
"""
import argparse
import hashlib
import os
import platform
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_v32_engine as V  # noqa: E402

E = V.E
PLAN = os.path.join("data", "pilot_v32", "PILOT_PLAN_v3.2_2026-11-22.md")
LOCK = os.path.join("data", "pilot_v32", "plan_v32_lock.txt")
SEED = 20261122
N_PERM = 999
ALPHA = 0.05
MIN_SITE = 5
# synthetic modes, on top of repression 0.20 SD per validated miRNA:
#   coop   : cooperation in 25% of close-site triplets, strength Exponential(mean 0.10 SD) ('Sp25_0.10' of v3.2 check 2;
#            realistic, power about 40%, so a single run may well not reject)
#   strong : cooperation in 40% of close-site triplets, fixed 0.30 SD (as the v3.1 simulate mode; pipeline check)
SIM = {"coop": (0.25, 0.10, "exponential"), "strong": (0.40, 0.30, "fixed")}
SIM_REP = 0.20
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
    """(1 + #{null <= observed}) / (1 + B): small = cooperative direction."""
    return (1 + np.sum(np.asarray(null) <= obs)) / (1 + len(null))


def main():
    global _log
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", choices=["null", "coop", "strong"])
    ap.add_argument("--perms", type=int, default=N_PERM)
    ap.add_argument("--out", help="output folder (simulate mode only; for pipeline checks)")
    args = ap.parse_args()
    if args.out and not args.simulate:
        sys.exit("--out is only allowed with --simulate; the real run always writes data/pilot_v32_results/")
    out_dir = args.out or os.path.join("data", f"pilot_v32_results_SIMULATED_{args.simulate}" if args.simulate else "pilot_v32_results")
    if not args.simulate:
        if not (os.path.exists(PLAN) and os.path.exists(LOCK)):
            sys.exit("Plan v3.2 not locked. Read it, then run: python lock_plan_v32.py")
        if sha256(PLAN) not in open(LOCK, encoding="utf-8").read():
            sys.exit("Plan v3.2 changed after locking. Log a deviation and re-lock before running.")
    if os.path.exists(out_dir) and os.listdir(out_dir):
        sys.exit(f"{out_dir} already has results; refusing to overwrite. Rename or move it first.")
    os.makedirs(out_dir, exist_ok=True)
    _log = open(os.path.join(out_dir, "pilot_log.txt"), "w", encoding="utf-8")
    rng = np.random.default_rng(SEED)
    say(f"Pilot v3.2 run {pd.Timestamp.now().isoformat(timespec='seconds')}  "
        f"mode={'SIMULATED (' + args.simulate + ')' if args.simulate else 'REAL'}")
    if os.path.exists(PLAN):
        say(f"plan: {PLAN}  sha256={sha256(PLAN)}")

    d = E.load()
    tum, mi, mr = d["tum"], d["mi"], d["mr"]
    header("1. CANDIDATE SET, PLACEBOS, FAKE PAIRS, SPACING, SITE STRATA (fixed; no outcome data used)")
    st = V.build(d)
    for k, val in st.info.items():
        say(f"  {k}: {val}")
    V.setup_spacing(st, pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet")))
    sym = d["gfeat"]["gene_name"]
    id_of = {sym.get(g, g): g for g in np.unique(st.trip_gene)}
    loo = [(s, id_of[s]) for s in V.LOO_GENES if s in id_of]
    say(f"  fake pairs per real pair: {pd.Series(st.n_fake).value_counts().to_dict()}")
    say(f"  spacing classes: close (13-35 nt) = {int(st.close.sum())} triplets on {len(set(st.trip_gene[st.close]))} "
        f"genes; far (>100 nt) = {int(st.far.sum())}; other = {int((~st.close & ~st.far).sum())}")
    say(f"  SPw_st cells (gene x site-count bin with close and far triplets): {len(st.cells)} on "
        f"{len({g for g, _, _ in st.cells})} genes, using {sum(len(c) for _, c, _ in st.cells)} close triplets")
    say(f"  leave-one-gene-out genes: {[s for s, _ in loo]}")
    Zm = np.array([E.zs(mi.loc[m].to_numpy(float)) for m in st.mirs])
    M = mr.loc[st.genes].astype(float)
    tt = tum.copy()
    if args.simulate:
        say(f"  *** SIMULATION MODE ({args.simulate}): gene expression is SYNTHETIC "
            "(within-plate shuffled + planted signal) ***")
        perm = E.plate_permutation(tum, np.random.default_rng(7))
        M = M.iloc[:, perm]
        M.columns = mr.columns
        tt["mrna_library"] = tum["mrna_library"].to_numpy()[perm]
        sd = M.std(axis=1)
        regA = st.A[st.A.gene_id.isin(set(st.T.gene_id))].groupby("gene_id")["mimat"].apply(list)
        for g, ms in regA.items():
            M.loc[g] = M.loc[g].to_numpy() - SIM_REP * sd[g] * np.sum([Zm[st.midx[m]] for m in ms], axis=0)
        msg = f"  planted: repression {SIM_REP} SD per validated miRNA on every target"
        if args.simulate in SIM:
            frac, mean, kind = SIM[args.simulate]
            r8 = np.random.default_rng(8)
            close_pos = np.where(st.close)[0]
            pos = r8.choice(close_pos, int(round(frac * len(close_pos))), replace=False)
            delta = r8.exponential(mean, len(pos)) if kind == "exponential" else np.full(len(pos), mean)
            for p, dl in zip(pos, delta):
                x = st.T.loc[st.trip_idx[p]]
                M.loc[x.gene_id] = M.loc[x.gene_id].to_numpy() - dl * sd[x.gene_id] * Zm[st.midx[x.mirna_a]] * Zm[st.midx[x.mirna_b]]
            msg += (f"; cooperation in {len(pos)} of {len(close_pos)} close-site triplets, strength {kind} (mean "
                    f"{mean} SD; realised mean {delta.mean():.3f}, max {delta.max():.3f})")
        else:
            msg += "; NO cooperation planted"
        say(msg)
    Yz = V.zrows(M.to_numpy())
    cov = E.covariates(tt)

    header("2. OBSERVED STATISTICS")
    v = V.did_vector(st, Yz, Zm, cov)
    obs = V.stats_from(st, v, loo)
    comp = pd.DataFrame({"t_idx": st.trip_idx, "gene_id": st.trip_gene, "did": v, "site_distance_nt": st.dist,
                         "close": st.close, "far": st.far, "site_count_bin": st.site_bin}).merge(
        st.T, left_on="t_idx", right_index=True, suffixes=("", "_T"))
    assert (comp.t_idx.to_numpy() == st.trip_idx).all(), "triplet order changed in merge"
    comp["symbol"] = comp.gene_id.map(sym)
    comp["name_a"], comp["name_b"] = comp.mirna_a.map(d["feats"]["name"]), comp.mirna_b.map(d["feats"]["name"])
    comp.to_csv(os.path.join(out_dir, "triplet_did.csv"), index=False)
    gc = V.gene_contrasts(v, st.cells)
    pd.DataFrame([{"gene_id": g, "symbol": sym.get(g, g), "close_triplets_used": int(n), "stratified_contrast": c,
                   "formula_variance": vv} for g, (c, vv, n) in gc.items()]).sort_values(
        "close_triplets_used", ascending=False).to_csv(os.path.join(out_dir, "gene_spacing_contrasts.csv"), index=False)
    for k in ["D3", "SPw_st", "D3_gene_weighted", "SPw", "SP"]:
        say(f"  {k} = {obs[k]:.4f}")
    say(f"  mean DiD: close {v[st.close].mean():.4f}; far {v[st.far].mean():.4f} (descriptive)")

    header(f"3. WITHIN-PLATE PERMUTATION NULL ({args.perms} permutations)")
    null = {k: [] for k in obs}
    null_did = np.empty((args.perms, len(v)))
    for b in range(args.perms):
        Zb, tb = V.permuted_inputs(tt, Zm, rng)
        vb = V.did_vector(st, Yz, Zb, E.covariates(tb))
        null_did[b] = vb
        s = V.stats_from(st, vb, loo)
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
    for k in ["D3", "SPw_st"]:
        say(f"  {k}: observed {obs[k]:.4f}; null mean {null[k].mean():.4f}, SD {null[k].std(ddof=1):.4f}; "
            f"z = {res[k][1]:.2f}; one-sided p = {res[k][0]:.4f}")
    adj = V.holm(res["D3"][0], res["SPw_st"][0], ALPHA)

    header("4. CANDIDATE RANKING (exploratory; plan section 8b)")
    # per triplet: one-sided permutation p from the same permutations; BH q across all triplets
    pt = (1 + (null_did <= v[None, :]).sum(axis=0)) / (1 + args.perms)
    comp["perm_p"] = pt
    comp["bh_q"] = E.bh(pt)
    comp["pair"] = comp.name_a + " + " + comp.name_b
    cand = comp.sort_values(["perm_p", "did"]).reset_index(drop=True)
    cand.insert(0, "rank", np.arange(1, len(cand) + 1))
    cand[["rank", "symbol", "pair", "did", "perm_p", "bh_q", "site_distance_nt", "close", "far", "r_ab", "gene_id",
          "mirna_a", "mirna_b"]].to_csv(os.path.join(out_dir, "candidate_triplets.csv"), index=False)
    # per miRNA pair: mean DiD over the pair's triplets (all its shared tier A targets); same permutations
    pid = comp.groupby(["mirna_a", "mirna_b"]).ngroup().to_numpy()
    npair = pid.max() + 1
    cnt = np.bincount(pid, minlength=npair)
    pobs = np.bincount(pid, weights=v, minlength=npair) / cnt
    pnull = np.stack([np.bincount(pid, weights=nb, minlength=npair) / cnt for nb in null_did])
    pp = (1 + (pnull <= pobs[None, :]).sum(axis=0)) / (1 + args.perms)
    first = comp.groupby(pid).first()
    pairs = pd.DataFrame({"pair": first["pair"].to_numpy(), "mirna_a": first.mirna_a.to_numpy(),
                          "mirna_b": first.mirna_b.to_numpy(), "n_shared_targets": cnt, "mean_did": pobs,
                          "perm_p": pp, "bh_q": E.bh(pp),
                          "targets": comp.groupby(pid)["symbol"].apply(lambda x: ";".join(sorted(map(str, x)))).to_numpy(),
                          "n_close_targets": comp.groupby(pid)["close"].sum().to_numpy()})
    pairs = pairs.sort_values(["perm_p", "mean_did"]).reset_index(drop=True)
    pairs.insert(0, "rank", np.arange(1, len(pairs) + 1))
    pairs.to_csv(os.path.join(out_dir, "candidate_pairs.csv"), index=False)
    say(f"  triplets with BH q <= 0.10: {int((comp.bh_q <= 0.10).sum())} of {len(comp)}; "
        f"miRNA pairs with BH q <= 0.10: {int((pairs.bh_q <= 0.10).sum())} of {len(pairs)}")
    say(f"  smallest triplet p = {cand.perm_p.min():.4f} (floor with {args.perms} permutations: {1 / (1 + args.perms):.4f})")
    say("  top 15 triplets (by permutation p, then DiD):")
    for r in cand.head(15).itertuples():
        say(f"    {r.rank:>2}. {r.symbol:<9} {r.pair:<38} DiD {r.did:+.2f}  p {r.perm_p:.4f}  q {r.bh_q:.3f}  "
            f"{'close' if r.close else ('far' if r.far else 'other')} ({'' if pd.isna(r.site_distance_nt) else int(r.site_distance_nt)} nt)")
    say("  top 10 miRNA pairs (mean DiD over shared tier A targets):")
    for r in pairs.head(10).itertuples():
        say(f"    {r.rank:>2}. {r.pair:<38} {r.n_shared_targets} targets  mean DiD {r.mean_did:+.2f}  p {r.perm_p:.4f}  q {r.bh_q:.3f}")

    header("5. PRE-SPECIFIED SENSITIVITY ANALYSES (descriptive)")
    rows = []
    for k, what in [("D3_gene_weighted", "S0 gene-weighted D3"), ("SPw", "S6 unstudentized within-gene SPw (v3.1)"),
                    ("SP", "S7 pooled SP")] + [(f"D3_without_{s}", f"S4 D3 without {s}") for s, _ in loo] + \
                   [(f"SPw_st_without_{s}", f"S8 SPw_st without {s}") for s, _ in loo]:
        rows.append({"analysis": what, "statistic": obs[k], "z_vs_own_null": res[k][1], "one_sided_p_own_null": res[k][0]})
        say(f"  {what}: {obs[k]:.4f} (z {res[k][1]:.2f}, p {res[k][0]:.4f}; own permutation null)")
    g = d["gfeat"]
    sym2id = g[g.index.isin(mr.index)].reset_index().set_index("gene_name")["gene_id"]
    real = not args.simulate

    def marker_scores(groups):
        cols = []
        for genes in groups.values():
            ids = [sym2id[s] for s in genes if s in sym2id.index and sym2id[s] in mr.index]
            cols.append(E.zs(mr.loc[ids].to_numpy(float).T).mean(axis=1))
        return np.column_stack(cols)
    flagged = (tum["mirna_qc_flag"].astype(str).str.lower().isin(["true", "1"]) |
               tum["mrna_qc_flag"].astype(str).str.lower().isin(["true", "1"])).to_numpy()
    keep = ~flagged
    site_c = tum["site"].where(tum["site"].map(tum["site"].value_counts()) >= MIN_SITE, "other")
    site = pd.get_dummies(site_c, drop_first=True, dtype=float).to_numpy()
    analyses = {}
    if real:
        analyses["S1 plus composition scores"] = (Yz, Zm, E.covariates(tt, marker_scores(E.MARKERS)))
        analyses["S1b plus programme scores"] = (Yz, Zm, E.covariates(tt, marker_scores(V.PROGRAMS)))
    else:
        say("  (simulate mode: marker-score sensitivities skipped; markers would come from synthetic data)")
    analyses["S2 exclude QC-flagged tumours"] = (V.zrows(M.to_numpy()[:, keep]), V.zrows(Zm[:, keep]),
                                                 E.covariates(tt[keep].reset_index(drop=True)))
    analyses["S5 plus source site"] = (Yz, Zm, E.covariates(tt, site))
    for name, (Y, Z, cv) in analyses.items():
        vs = V.did_vector(st, Y, Z, cv)
        s = V.stats_from(st, vs)
        zD = (s["D3"] - null["D3"].mean()) / null["D3"].std(ddof=1)
        zS = (s["SPw_st"] - null["SPw_st"].mean()) / null["SPw_st"].std(ddof=1)
        say(f"  {name}: D3 {s['D3']:.4f} (z {zD:.2f}); SPw_st {s['SPw_st']:.4f} (z {zS:.2f}) [z vs primary null]")
        rows.append({"analysis": name, "statistic": s["D3"], "z_vs_own_null": np.nan, "one_sided_p_own_null": np.nan,
                     "D3_z_vs_primary_null": zD, "SPw_st": s["SPw_st"], "SPw_st_z_vs_primary_null": zS})
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "sensitivity_summary.csv"), index=False)

    header("SUMMARY (Holm across H1 and H2; reject where adjusted p <= 0.05)")
    (pD, zD), (pS, zS) = res["D3"], res["SPw_st"]
    rD, rS = adj[0] <= ALPHA, adj[1] <= ALPHA
    say(f"  H1  D3     = {obs['D3']:.4f}; z = {zD:.2f}; one-sided p = {pD:.4f}; Holm-adjusted p = {adj[0]:.4f} -> "
        f"{'REJECT: pair-specific association consistent with cooperation' if rD else 'not rejected'}")
    say(f"  H2  SPw_st = {obs['SPw_st']:.4f}; z = {zS:.2f}; one-sided p = {pS:.4f}; Holm-adjusted p = {adj[1]:.4f} -> "
        f"{'REJECT: stronger effect at close sites (13-35 nt), within gene and site-count stratum' if rS else 'not rejected'}")
    row = {(True, True): 1, (True, False): 2, (False, True): 3, (False, False): 4}[(bool(rD), bool(rS))]
    say(f"  interpretation: plan section 7, row {row}")
    if zD > 1.96:
        say("  note: D3 lies on the non-cooperative side (z > +1.96); D3 not interpreted (plan section 7, row 5).")
    with open(os.path.join(out_dir, "versions.txt"), "w") as f:
        for k, val in {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                       "pandas": pd.__version__, "seed": SEED, "permutations": args.perms, "alpha": ALPHA,
                       "close_nt": V.CLOSE, "far_min_nt": V.FAR_MIN, "site_bin_cap": V.SITE_BIN_CAP,
                       "mode": args.simulate or "real"}.items():
            f.write(f"{k}: {val}\n")
    say(f"\nOutputs in {out_dir}")
    _log.close()


if __name__ == "__main__":
    main()

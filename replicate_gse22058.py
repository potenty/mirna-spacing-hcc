"""
Stage-2 replication of pilot v3.2 in GSE22058 (96 tumours). Implements
data/gse22058_replication/ADDENDUM_R1_GSE22058_2026-11-23.md. The TCGA pilot (v3.2) is not changed.

    python replicate_gse22058.py --simulate null     # synthetic: within-batch shuffled mRNA + repression only
    python replicate_gse22058.py --simulate strong   # synthetic: + strong close-site cooperation (pipeline check)
    python replicate_gse22058.py                     # real replication; requires the addendum lock

Never overwrites an existing results folder.
"""
import argparse
import hashlib
import os
import platform
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gse22058_engine as R  # noqa: E402
import pilot_v32_engine as V  # noqa: E402

ADDENDUM = os.path.join("data", "gse22058_replication", "ADDENDUM_R1_GSE22058_2026-11-23.md")
LOCK = os.path.join("data", "gse22058_replication", "addendum_lock.txt")
TCGA_RESULTS = os.path.join("data", "pilot_v32_results")
SEED = 20261123
N_PERM = 999
ALPHA = 0.05
CANDIDATES = [("TET2", "hsa-miR-26a-5p", "hsa-miR-125b-5p"), ("GRHL1", "hsa-miR-100-5p", "hsa-miR-125a-5p"),
              ("FOXP1", "hsa-miR-19a-3p", "hsa-miR-34a-5p")]
ALPHA_CAND = ALPHA / len(CANDIDATES)          # family 2 (candidate checks): Bonferroni within the family
LOO = list(V.LOO_GENES) + ["TET2"]            # leave-one-gene-out sensitivity genes (TET2 pre-specified in R1)
N_TCGA, N_GSE = 367, 96
_log = None


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t, flush=True)
    if _log:
        _log.write(t + "\n"); _log.flush()


def header(t):
    say("\n" + "=" * 78); say(t); say("=" * 78)


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def one_sided(obs, null):
    return (1 + np.sum(np.asarray(null) <= obs)) / (1 + len(null))


def main():
    global _log
    ap = argparse.ArgumentParser()
    ap.add_argument("--simulate", choices=["null", "strong"])
    ap.add_argument("--perms", type=int, default=N_PERM)
    ap.add_argument("--out", help="output folder (simulate mode only; for pipeline checks)")
    args = ap.parse_args()
    if args.out and not args.simulate:
        sys.exit("--out is only allowed with --simulate")
    out = args.out or os.path.join("data", "gse22058_replication",
                                   f"results_SIMULATED_{args.simulate}" if args.simulate else "results")
    if not args.simulate:
        if not (os.path.exists(ADDENDUM) and os.path.exists(LOCK)):
            sys.exit("Addendum not locked. Read it, then run: python lock_addendum_gse22058.py")
        if sha256(ADDENDUM) not in open(LOCK, encoding="utf-8").read():
            sys.exit("Addendum changed after locking. Log a deviation and re-lock before running.")
    if os.path.exists(out) and os.listdir(out):
        sys.exit(f"{out} already has results; refusing to overwrite.")
    os.makedirs(out, exist_ok=True)
    _log = open(os.path.join(out, "replication_log.txt"), "w", encoding="utf-8")
    rng = np.random.default_rng(SEED)
    say(f"GSE22058 replication run {pd.Timestamp.now().isoformat(timespec='seconds')}  "
        f"mode={'SIMULATED (' + args.simulate + ')' if args.simulate else 'REAL'}")
    if os.path.exists(ADDENDUM):
        say(f"addendum: {ADDENDUM}  sha256={sha256(ADDENDUM)}")

    dt, dg = R.load()
    header("1. CANDIDATE SET (locked TCGA set restricted to GSE22058), PLACEBOS, FAKE PAIRS, SPACING")
    st = R.build(dt, dg)
    for k, v in st.info.items():
        say(f"  {k}: {v}")
    sym = dt["gfeat"]["gene_name"]; nm = dt["feats"]["name"]
    say(f"  close = {int(st.close.sum())}; far = {int(st.far.sum())}; SPw_st cells = {len(st.cells)} on "
        f"{len({g for g, _, _ in st.cells})} genes using {sum(len(c) for _, c, _ in st.cells)} close triplets")
    id_of = {sym.get(g, g): g for g in np.unique(st.trip_gene)}
    loo = [(s, id_of[s]) for s in LOO if s in id_of]
    say(f"  leave-one-gene-out genes present: {[s for s, _ in loo]}")
    tum = dg["tum"]
    say(f"  tumours: {len(tum)}; batches {tum.batch.value_counts().sort_index().to_dict()}")
    Zm = np.array([V.E.zs(dg["mi"].loc[m].to_numpy(float)) for m in st.mirs])
    M = dg["mr"].loc[st.genes].astype(float)
    if args.simulate:
        say(f"  *** SIMULATION MODE ({args.simulate}): mRNA shuffled within batch + planted signal ***")
        perm = V.V31.within_plate_perm(tum["batch"].to_numpy(), np.random.default_rng(7))
        M = pd.DataFrame(M.to_numpy()[:, perm], index=M.index, columns=M.columns)
        sd = M.std(axis=1)
        regA = st.A[st.A.gene_id.isin(set(st.T.gene_id))].groupby("gene_id")["mimat"].apply(list)
        for g, ms in regA.items():
            M.loc[g] = M.loc[g].to_numpy() - 0.20 * sd[g] * np.sum([Zm[st.midx[m]] for m in ms], axis=0)
        if args.simulate == "strong":
            close_pos = np.where(st.close)[0]
            pos = np.random.default_rng(8).choice(close_pos, int(round(0.40 * len(close_pos))), replace=False)
            for p in pos:
                x = st.T.loc[st.trip_idx[p]]
                M.loc[x.gene_id] = M.loc[x.gene_id].to_numpy() - 0.30 * sd[x.gene_id] * Zm[st.midx[x.mirna_a]] * Zm[st.midx[x.mirna_b]]
            say(f"  planted: repression 0.20 SD per validated miRNA; cooperation 0.30 SD in {len(pos)} close-site triplets")
        else:
            say("  planted: repression 0.20 SD per validated miRNA; NO cooperation")
    Yz = V.zrows(M.to_numpy())
    cov = R.covariates(tum)

    header("2. OBSERVED STATISTICS")
    v = V.did_vector(st, Yz, Zm, cov)
    obs = V.stats_from(st, v, loo)
    comp = pd.DataFrame({"t_idx": st.trip_idx, "gene_id": st.trip_gene, "did": v, "site_distance_nt": st.dist,
                         "close": st.close, "far": st.far, "site_count_bin": st.site_bin}).merge(
        st.T, left_on="t_idx", right_index=True, suffixes=("", "_T"))
    assert (comp.t_idx.to_numpy() == st.trip_idx).all()
    comp["symbol"] = comp.gene_id.map(sym)
    comp["pair"] = comp.mirna_a.map(nm) + " + " + comp.mirna_b.map(nm)
    for k in ["D3", "SPw_st", "D3_gene_weighted", "SPw", "SP"]:
        say(f"  {k} = {obs[k]:.4f}")

    header(f"3. WITHIN-BATCH PERMUTATION NULL ({args.perms} permutations)")
    null = {k: [] for k in obs}
    null_did = np.empty((args.perms, len(v)))
    for b in range(args.perms):
        Zb, _ = R.permuted_inputs(tum, Zm, rng)
        vb = V.did_vector(st, Yz, Zb, cov)
        null_did[b] = vb
        s = V.stats_from(st, vb, loo)
        for k in obs:
            null[k].append(s[k])
        if (b + 1) % 100 == 0:
            say(f"  {b + 1}/{args.perms}")
    null = {k: np.array(x) for k, x in null.items()}
    pd.DataFrame(null).to_csv(os.path.join(out, "permutation_null.csv"), index=False)
    res = {k: (one_sided(obs[k], null[k]), (obs[k] - null[k].mean()) / null[k].std(ddof=1)) for k in obs}
    for k in ["SPw_st", "D3"]:
        say(f"  {k}: observed {obs[k]:.4f}; null mean {null[k].mean():.4f}, SD {null[k].std(ddof=1):.4f}; "
            f"z = {res[k][1]:.2f}; one-sided p = {res[k][0]:.4f}")
    comp["perm_p"] = (1 + (null_did <= v[None, :]).sum(axis=0)) / (1 + args.perms)
    comp.to_csv(os.path.join(out, "triplet_did.csv"), index=False)
    gc = V.gene_contrasts(v, st.cells)
    pd.DataFrame([{"gene_id": g, "symbol": sym.get(g, g), "close_triplets_used": int(n), "stratified_contrast": c}
                  for g, (c, vv, n) in gc.items()]).sort_values("close_triplets_used", ascending=False).to_csv(
        os.path.join(out, "gene_spacing_contrasts.csv"), index=False)

    header("4. FAMILY 2: PRE-SPECIFIED CANDIDATE CHECKS (Bonferroni within family: one-sided p <= 0.0167)")
    crow = []
    for g, a, b in CANDIDATES:
        hit = comp[(comp.symbol == g) & (comp.pair.isin([f"{a} + {b}", f"{b} + {a}"]))]
        if hit.empty:
            say(f"  {g} / {a} + {b}: not measurable"); crow.append({"gene": g, "pair": f"{a} + {b}", "measurable": False}); continue
        r = hit.iloc[0]
        dec = "consistent (p <= 0.0167)" if r.perm_p <= ALPHA_CAND else ("same direction, not significant" if r.did < 0 else "opposite direction")
        say(f"  {g} / {r.pair}: DiD {r.did:+.3f}; one-sided p {r.perm_p:.4f} -> {dec}")
        crow.append({"gene": g, "pair": r.pair, "measurable": True, "did": r.did, "perm_p": r.perm_p, "decision": dec})
    pd.DataFrame(crow).to_csv(os.path.join(out, "candidate_check.csv"), index=False)

    header("5. COMPARISON WITH TCGA (descriptive)")
    if args.simulate:
        say("  (simulate mode: computed only to test the code; comparing synthetic data with TCGA is meaningless)")
    if os.path.exists(os.path.join(TCGA_RESULTS, "triplet_did.csv")):
        tc = pd.read_csv(os.path.join(TCGA_RESULTS, "triplet_did.csv"))[["mirna_a", "mirna_b", "gene_id", "did"]]
        mg = comp.merge(tc, on=["mirna_a", "mirna_b", "gene_id"], suffixes=("_gse", "_tcga"))
        rho = stats.spearmanr(mg.did_gse, mg.did_tcga).correlation
        say(f"  shared triplets: {len(mg)}; Spearman correlation of DiD, TCGA vs GSE22058: {rho:.3f} (no p-value: triplets are dependent)")
        top = pd.read_csv(os.path.join(TCGA_RESULTS, "candidate_triplets.csv")).head(15)
        tm = top.merge(comp[["mirna_a", "mirna_b", "gene_id", "did"]], on=["mirna_a", "mirna_b", "gene_id"], how="left")
        say(f"  TCGA top-15 triplets measurable here: {int(tm.did_y.notna().sum())}; negative DiD in GSE22058: "
            f"{int((tm.did_y < 0).sum())}")
        tl = open(os.path.join(TCGA_RESULTS, "pilot_log.txt")).read()
        import re
        zt = float(re.search(r"SPw_st: observed .*?z = (-?[\d.]+)", tl).group(1))
        zc = (zt * np.sqrt(N_TCGA) + res["SPw_st"][1] * np.sqrt(N_GSE)) / np.sqrt(N_TCGA + N_GSE)
        say(f"  SPw_st z: TCGA {zt:.2f}; GSE22058 {res['SPw_st'][1]:.2f}; sample-size-weighted combined z {zc:.2f} "
            f"(descriptive only)")
    else:
        say("  TCGA results not found; comparison skipped")

    header("6. SENSITIVITY ANALYSES (descriptive)")
    rows = []
    for k, what in [("D3_gene_weighted", "gene-weighted D3")] + [(f"SPw_st_without_{s}", f"SPw_st without {s}") for s, _ in loo]:
        say(f"  {what}: {obs[k]:.4f} (z {res[k][1]:.2f}, one-sided p {res[k][0]:.4f}; own permutation null)")
        rows.append({"analysis": what, "statistic": obs[k], "z": res[k][1], "p_own_null": res[k][0]})
    smp = pd.read_csv(os.path.join(R.PREP, "gse_samples.csv"))
    for what, keep in [("exclude batch S5 (9 tumours)", (tum.batch != "S5").to_numpy()),
                       ("exclude patient 74 (replicate arrays averaged)", (smp.patient != 74).to_numpy())]:
        s = V.stats_from(st, V.did_vector(st, V.zrows(M.to_numpy()[:, keep]), V.zrows(Zm[:, keep]),
                                          R.covariates(tum[keep].reset_index(drop=True))))
        zD = (s["D3"] - null["D3"].mean()) / null["D3"].std(ddof=1)
        zS = (s["SPw_st"] - null["SPw_st"].mean()) / null["SPw_st"].std(ddof=1)
        say(f"  {what}: D3 z {zD:.2f}; SPw_st z {zS:.2f} [vs primary null]")
        rows.append({"analysis": what, "D3_z_vs_primary_null": zD, "SPw_st_z_vs_primary_null": zS})
    pd.DataFrame(rows).to_csv(os.path.join(out, "sensitivity_summary.csv"), index=False)

    header("SUMMARY (addendum section 4)")
    pS, zS = res["SPw_st"]; pD, zD = res["D3"]
    row = 1 if pS <= ALPHA else (2 if zS < 0 else 3)
    say(f"  FAMILY 1 (primary)  SPw_st = {obs['SPw_st']:.4f}; z = {zS:.2f}; one-sided p = {pS:.4f} -> "
        + ("INDEPENDENT SUPPORT for the suggestive TCGA association (not replication of an established discovery)"
           if row == 1 else ("no independent support: same direction, not significant" if row == 2
                             else "no independent support: no lean or opposite direction")))
    if "SPw_st_without_TET2" in res:
        say(f"  leave-TET2-out (descriptive): SPw_st z = {res['SPw_st_without_TET2'][1]:.2f}; one-sided p = "
            f"{res['SPw_st_without_TET2'][0]:.4f}")
    say(f"  FAMILY 2 (candidates): see section 4 above; judged at p <= {ALPHA_CAND:.4f} each; not used for the primary conclusion")
    say(f"  NOT A TEST  D3 = {obs['D3']:.4f}; z = {zD:.2f}; one-sided p = {pD:.4f} (descriptive; no claim)")
    say(f"  interpretation: addendum section 4, row {row}")
    with open(os.path.join(out, "versions.txt"), "w") as f:
        for k, val in {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                       "pandas": pd.__version__, "seed": SEED, "permutations": args.perms,
                       "mode": args.simulate or "real"}.items():
            f.write(f"{k}: {val}\n")
    say(f"\nOutputs in {out}")
    _log.close()


if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    main()

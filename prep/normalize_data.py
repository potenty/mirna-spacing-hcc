"""
Normalize TCGA-LIHC and GSE22058 into analysis-ready tables (workflow step 3).

Does NOT start the miRNA-pair analysis. Thresholds marked PROVISIONAL are
defaults to be confirmed in the locked analysis plan; full (unfiltered)
normalized miRNA matrices are kept so the plan can choose a different cutoff.

TCGA-LIHC (sequencing counts)
  miRNA : CPM (denominator = mature-miRNA reads per sample) -> log2(CPM + 1).
          All mature miRNAs kept; filter flags at CPM 1 / 10 / 100
          (>= threshold in >= 50% of tumors AND >= 50% of normals).
  mRNA  : CPM (denominator = all gene counts per sample) -> log2(CPM + 1).
          Kept: genes with CPM >= 1 in >= 50% of tumors AND normals (PROVISIONAL).
GSE22058 (2010 arrays)
  miRNA : values already log-scale (base unverified); NOT transformed.
          Only probes with primary_eligible = True in probe_eligibility.csv;
          rows renamed to MIMAT; 3' variants flagged.
  mRNA  : linear intensities -> log2. Probes mapped to gene symbols with the
          GPL6793 annotation (downloaded from NCBI GEO). Probes with no symbol or
          several symbols dropped. When several probes measure one gene, the probe
          with the highest mean log2 intensity is kept (PROVISIONAL, documented).
          Technical replicates (same patient, tissue and RNA ID; only patient 74)
          are averaged on the log2 scale.
  Samples: miRNA and mRNA aligned by patient and tissue.

Quality control is reported, never applied automatically (no samples removed).

Outputs (data/normalized/):
  tcga_mirna_log2cpm.parquet       all mature miRNAs x 417 samples
  tcga_mirna_features.csv          per-miRNA CPM summaries, filter flags, reference flags
  tcga_mrna_log2cpm.parquet        filtered genes x 417 samples
  tcga_mrna_features.csv           per-gene info and filter flags (all genes)
  tcga_samples.csv                 sample sheet + QC metrics
  gse22058_mirna.parquet           eligible miRNAs (MIMAT) x 192 aligned samples
  gse22058_mrna_log2.parquet       genes x 192 aligned samples
  gse22058_mrna_probe_choice.csv   probe -> gene mapping and which probe was kept
  gse22058_samples.csv             aligned sample sheet + QC metrics
  manifest.csv                     inputs and outputs with SHA-256
  normalization_report.txt         everything printed on screen
"""

import datetime as dt
import gzip
import hashlib
import os
import re
import sys

import numpy as np
import pandas as pd
import requests

TCGA = os.path.join("data", "tcga_lihc")
GEO = os.path.join("data", "geo")
MAP = os.path.join("data", "mapping")
OUT = os.path.join("data", "normalized")
os.makedirs(OUT, exist_ok=True)

GPL6793_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6793/soft/GPL6793_family.soft.gz"
GPL6793_PATH = os.path.join(GEO, "GPL6793_family.soft.gz")
INPUTS = {
    "tcga_mirna": os.path.join(TCGA, "mirna_mature_counts.parquet"),
    "tcga_mrna": os.path.join(TCGA, "mrna_counts.parquet"),
    "tcga_genes": os.path.join(TCGA, "gene_info.csv"),
    "tcga_sheet": os.path.join(TCGA, "samples.csv"),
    "gse_mirna": os.path.join(GEO, "GSE22058-GPL10457_series_matrix.txt.gz"),
    "gse_mirna_meta": os.path.join(GEO, "GSE22058_GPL10457_samples.csv"),
    "gse_mrna": os.path.join(GEO, "GSE22058-GPL6793_series_matrix.txt.gz"),
    "gse_mrna_meta": os.path.join(GEO, "GSE22058_GPL6793_samples.csv"),
    "eligibility": os.path.join(MAP, "probe_eligibility.csv"),
    "tcga_mirna_ref": os.path.join(MAP, "tcga_mature_mirnas.csv"),
}
MIRNA_CPM_THRESHOLDS = (1, 10, 100)
MRNA_CPM_MIN = 1          # PROVISIONAL
MIN_SHARE = 0.5           # share of tumors AND of normals that must pass

_log = open(os.path.join(OUT, "normalization_report.txt"), "w", encoding="utf-8")


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t)
    _log.write(t + "\n")


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def passes(cpm, tum, nor, thr):
    return ((cpm[tum] >= thr).mean(axis=1) >= MIN_SHARE) & ((cpm[nor] >= thr).mean(axis=1) >= MIN_SHARE)


def qc_flags(mat, label):
    """Per-sample median and correlation to the group-wide median profile.
    Flags (does not remove) samples more than 3 SD from the rest."""
    med = mat.median(axis=0)
    ref = mat.median(axis=1)
    r = mat.apply(lambda c: np.corrcoef(c, ref)[0, 1])
    z_med = (med - med.mean()) / med.std()
    z_r = (r - r.mean()) / r.std()
    flag = (z_med.abs() > 3) | (z_r < -3)
    return pd.DataFrame({f"{label}_median": med, f"{label}_corr_to_median": r,
                         f"{label}_qc_flag": flag})


# ================================================================== TCGA
def tcga():
    header("1. TCGA-LIHC")
    sheet = pd.read_csv(INPUTS["tcga_sheet"])
    mi = pd.read_parquet(INPUTS["tcga_mirna"])
    mr = pd.read_parquet(INPUTS["tcga_mrna"])
    genes = pd.read_csv(INPUTS["tcga_genes"]).set_index("gene_id")
    ref = pd.read_csv(INPUTS["tcga_mirna_ref"]).set_index("mimat")

    samples = sheet["sample"].tolist()
    assert set(mi.columns) == set(samples) == set(mr.columns), "sample sets differ"
    mi, mr = mi[samples], mr[samples]                       # identical column order
    assert not mi.isna().any().any() and not mr.isna().any().any(), "missing values"
    assert mi.index.is_unique and mr.index.is_unique
    assert mr.index.isin(genes.index).all(), "genes missing from gene_info.csv"
    tum = sheet.loc[sheet.tissue == "tumor", "sample"]
    nor = sheet.loc[sheet.tissue == "normal", "sample"]
    say(f"  samples: {len(samples)} ({len(tum)} tumor, {len(nor)} normal); "
        f"patients: {sheet['patient'].nunique()}")

    # ---- miRNA
    lib_mi = mi.sum(axis=0)
    cpm_mi = mi / lib_mi * 1e6
    log_mi = np.log2(cpm_mi + 1).astype("float32")
    feat = pd.DataFrame({
        "name": ref["name"].reindex(mi.index).fillna(""),
        "in_reference": ref["in_reference"].reindex(mi.index).fillna(False),
        "median_cpm_tumor": cpm_mi[tum].median(axis=1),
        "median_cpm_normal": cpm_mi[nor].median(axis=1),
        "mean_log2cpm_tumor": log_mi[tum].mean(axis=1),
        "mean_log2cpm_normal": log_mi[nor].mean(axis=1),
    })
    for thr in MIRNA_CPM_THRESHOLDS:
        feat[f"pass_cpm{thr}"] = passes(cpm_mi, tum, nor, thr)
    # near-identical TCGA features (identical mature sequence from different loci)
    seq_groups = load_shared_sequence_groups()
    feat["shares_sequence_with"] = [seq_groups.get(a, "") for a in feat.index]
    say(f"  miRNA: {mi.shape[0]} mature miRNAs; library size (mature reads) "
        f"min {int(lib_mi.min()):,} / median {int(lib_mi.median()):,} / max {int(lib_mi.max()):,}")
    for thr in MIRNA_CPM_THRESHOLDS:
        say(f"    pass CPM>={thr}: {int(feat[f'pass_cpm{thr}'].sum())}")
    shared_pass = feat[(feat["shares_sequence_with"] != "") & feat["pass_cpm10"]]
    if len(shared_pass):
        say(f"    NOTE: {len(shared_pass)} CPM>=10 miRNAs share an identical sequence with another "
            "MIMAT (near-duplicate features): " + ", ".join(shared_pass["name"].replace("", "?")))

    # ---- mRNA
    lib_mr = mr.sum(axis=0)
    cpm_mr = mr / lib_mr * 1e6
    keep = passes(cpm_mr, tum, nor, MRNA_CPM_MIN)
    gfeat = genes.reindex(mr.index)[["gene_name", "gene_type"]].copy()
    gfeat["median_cpm_tumor"] = cpm_mr[tum].median(axis=1)
    gfeat["median_cpm_normal"] = cpm_mr[nor].median(axis=1)
    gfeat[f"pass_cpm{MRNA_CPM_MIN}"] = keep
    log_mr = np.log2(cpm_mr.loc[keep] + 1).astype("float32")
    say(f"  mRNA: {mr.shape[0]} genes; library size min {int(lib_mr.min()):,} / "
        f"median {int(lib_mr.median()):,} / max {int(lib_mr.max()):,}")
    say(f"    kept (CPM>={MRNA_CPM_MIN} in >=50% tumor AND normal, PROVISIONAL): {int(keep.sum())}")
    for gt, n in gfeat.loc[keep, "gene_type"].value_counts().head(4).items():
        say(f"      {gt}: {n}")
    dup_names = gfeat.loc[keep, "gene_name"].duplicated(keep=False).sum()
    say(f"    kept genes sharing a gene name with another kept gene: {int(dup_names)} "
        "(rows stay keyed by Ensembl ID)")

    # ---- QC (reported only)
    qc = pd.concat([
        qc_flags(log_mi.loc[feat["pass_cpm10"]], "mirna"),
        qc_flags(log_mr, "mrna"),
    ], axis=1)
    qc["mirna_library"] = lib_mi
    qc["mrna_library"] = lib_mr
    out_sheet = sheet.set_index("sample").join(qc).reset_index()
    flagged = out_sheet[out_sheet["mirna_qc_flag"] | out_sheet["mrna_qc_flag"]]
    say(f"  QC: samples flagged (>3 SD in median or low correlation; NOT removed): {len(flagged)}")
    for _, r in flagged.iterrows():
        say(f"    {r['sample']} ({r['tissue']}): miRNA flag {r['mirna_qc_flag']}, mRNA flag {r['mrna_qc_flag']}")

    log_mi.to_parquet(os.path.join(OUT, "tcga_mirna_log2cpm.parquet"))
    feat.sort_index().to_csv(os.path.join(OUT, "tcga_mirna_features.csv"), index_label="mimat")
    log_mr.to_parquet(os.path.join(OUT, "tcga_mrna_log2cpm.parquet"))
    gfeat.sort_index().to_csv(os.path.join(OUT, "tcga_mrna_features.csv"), index_label="gene_id")
    out_sheet.to_csv(os.path.join(OUT, "tcga_samples.csv"), index=False)
    return feat, gfeat, log_mr


def load_shared_sequence_groups():
    path = os.path.join(MAP, "mature.fa")
    if not os.path.exists(path):
        return {}
    seqs, cur = {}, None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                p = line[1:].split()
                cur = p[1] if (len(p) > 1 and p[0].startswith("hsa-")) else None
                if cur:
                    seqs[cur] = ""
            elif cur:
                seqs[cur] += line.upper()
    by_seq = {}
    for a, s in seqs.items():
        by_seq.setdefault(s, []).append(a)
    return {a: ";".join(sorted(x for x in grp if x != a))
            for grp in by_seq.values() if len(grp) > 1 for a in grp}


# ================================================================== GSE22058
def read_series(path):
    rows, hdr, inside = [], None, False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                p = [x.strip('"') for x in line.split("\t")]
                if hdr is None:
                    hdr = p
                else:
                    rows.append(p)
    t = pd.DataFrame(rows, columns=hdr).set_index("ID_REF")
    return t.apply(pd.to_numeric, errors="coerce")


def sample_table(meta_path):
    m = pd.read_csv(meta_path)
    return pd.DataFrame({
        "gsm": m["Sample_geo_accession"],
        "patient": m["Sample_characteristics_ch1"].str.replace("individual:", "").str.strip(),
        "tissue": m["Sample_characteristics_ch1_2"].map({
            "tissue: liver tumor": "tumor", "tissue: adjacent liver non-tumor": "normal"}),
        "rna_id": m["Sample_title"].str.extract(r"(RS-\d+)")[0],
    })


def fetch_gpl6793():
    if os.path.exists(GPL6793_PATH) and os.path.getsize(GPL6793_PATH) > 0:
        say(f"  using CACHED {GPL6793_PATH} (not downloaded this run)")
        return "cached before this run"
    say(f"  downloading {GPL6793_URL} ...")
    try:
        with requests.get(GPL6793_URL, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(GPL6793_PATH + ".part", "wb") as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
        os.replace(GPL6793_PATH + ".part", GPL6793_PATH)
    except Exception as e:
        sys.exit(f"\nCould not download the GPL6793 annotation ({type(e).__name__}).\n"
                 f"Download it in a browser from\n  {GPL6793_URL}\nand save it as\n"
                 f"  {os.path.abspath(GPL6793_PATH)}\nthen run this script again.")
    say("  DOWNLOADED")
    return dt.datetime.now().isoformat(timespec="seconds")


def load_gpl6793(tcga_symbols):
    rows, cols, inside, last = [], None, False, "unknown"
    with gzip.open(GPL6793_PATH, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Platform_last_update_date"):
                last = line.split("=", 1)[1].strip()
            if line.startswith("!platform_table_begin"):
                inside = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if inside:
                p = line.split("\t")
                if cols is None:
                    cols = p
                else:
                    rows.append(p + [""] * (len(cols) - len(p)))
    plat = pd.DataFrame(rows, columns=cols)
    say(f"  GPL6793 annotation: {len(plat)} probes; last update {last}")
    say(f"  columns: {list(plat.columns)}")

    # Choose the symbol column by overlap with TCGA gene names (not by guessing a name)
    best, best_share = None, 0.0
    for c in plat.columns[1:]:
        v = plat[c].astype(str).str.split(r"\s*///\s*").str[0].str.strip()
        share = v[v != ""].isin(tcga_symbols).mean() if (v != "").any() else 0
        if share > best_share:
            best, best_share = c, share
    if best is None or best_share < 0.3:
        sys.exit(f"\nCould not identify a gene-symbol column in GPL6793 (best: {best}, "
                 f"{best_share:.0%} overlap). Columns: {list(plat.columns)}")
    say(f"  gene symbols taken from column '{best}' "
        f"({best_share:.0%} of annotated values match TCGA gene names)")
    return plat.set_index(plat.columns[0]), best, last


def gse(tcga_symbols):
    header("2. GSE22058")
    # ---- miRNA
    mi = read_series(INPUTS["gse_mirna"])
    st_mi = sample_table(INPUTS["gse_mirna_meta"]).set_index("gsm").loc[mi.columns]
    el = pd.read_csv(INPUTS["eligibility"], dtype={"probe": str})
    el = el[el["primary_eligible"]]
    assert el["matched_mimat"].is_unique
    mi = mi.loc[el["probe"]]
    mi.index = el["matched_mimat"].values
    assert not mi.isna().any().any(), "missing miRNA values"
    say(f"  miRNA: {mi.shape[0]} eligible probes (renamed to MIMAT); "
        f"{int((el['mapping_category'] == '3prime_variant').sum())} are 3' variants; values NOT transformed")
    say(f"    values exactly -4.0 among eligible probes: {int(np.isclose(mi, -4.0).sum())} "
        "(kept as measured; detection not assessable)")
    assert not st_mi.duplicated(["patient", "tissue"]).any(), "miRNA replicates unexpected"

    # ---- mRNA
    mr = read_series(INPUTS["gse_mrna"])
    assert not mr.isna().any().any(), "missing mRNA values"
    assert (mr > 0).all().all(), "non-positive mRNA intensities; cannot log2"
    say(f"  mRNA: {mr.shape[0]} probes x {mr.shape[1]} samples; intensity range "
        f"{mr.min().min():.2f} to {mr.max().max():.1f} (linear) -> log2")
    lmr = np.log2(mr)

    retrieval = fetch_gpl6793()
    plat, sym_col, plat_date = load_gpl6793(tcga_symbols)
    sym = plat[sym_col].reindex(lmr.index).fillna("").astype(str).str.strip()
    multi = sym.str.contains("///")
    ok = (sym != "") & ~multi
    say(f"    probes with one symbol: {int(ok.sum())}; no symbol: {int((sym == '').sum())}; "
        f"several symbols (dropped): {int(multi.sum())}")
    choice = pd.DataFrame({"probe": lmr.index, "symbol": sym.values,
                           "mean_log2": lmr.mean(axis=1).values, "usable": ok.values})
    usable = choice[choice["usable"]].sort_values(["symbol", "mean_log2", "probe"],
                                                  ascending=[True, False, True], kind="mergesort")
    kept = usable.drop_duplicates("symbol", keep="first")
    choice["kept_for_gene"] = choice["probe"].isin(kept["probe"])
    choice["n_probes_for_gene"] = choice["symbol"].map(usable.groupby("symbol").size()).fillna(0).astype(int)
    say(f"    genes: {len(kept)} (probe with highest mean log2 kept when several; PROVISIONAL)")
    say(f"    genes measured by >1 probe: {int((usable.groupby('symbol').size() > 1).sum())}")
    say(f"    genes also present in TCGA gene names: {int(kept['symbol'].isin(tcga_symbols).sum())}")
    gmr = lmr.loc[kept["probe"]]
    gmr.index = kept["symbol"].values

    # ---- replicates (technical: same patient, tissue and RNA ID)
    st_mr = sample_table(INPUTS["gse_mrna_meta"]).set_index("gsm").loc[gmr.columns]
    grp = st_mr.groupby(["patient", "tissue"])
    reps = grp.size()
    for (p, t), n in reps[reps > 1].items():
        ids = st_mr[(st_mr.patient == p) & (st_mr.tissue == t)]["rna_id"].unique()
        assert len(ids) == 1, f"replicates for patient {p} {t} come from different RNA IDs"
        say(f"    patient {p} {t}: {n} technical replicates (RNA {ids[0]}) averaged on log2 scale")

    # ---- align miRNA and mRNA by patient + tissue
    key_mi = st_mi["patient"] + "|" + st_mi["tissue"]
    key_mr = st_mr["patient"] + "|" + st_mr["tissue"]
    gmr_avg = gmr.T.groupby(key_mr.values).mean().T
    mi.columns = key_mi.values
    keys = sorted(set(mi.columns) & set(gmr_avg.columns),
                  key=lambda k: (int(k.split("|")[0]), k.split("|")[1]))
    assert len(keys) == 192, f"expected 192 aligned samples, got {len(keys)}"
    mi_out = mi[keys].astype("float32")
    mr_out = gmr_avg[keys].astype("float32")

    samp = pd.DataFrame({"sample": keys,
                         "patient": [k.split("|")[0] for k in keys],
                         "tissue": [k.split("|")[1] for k in keys]})
    samp["mirna_gsm"] = samp["sample"].map(dict(zip(key_mi.values, key_mi.index)))
    gsm_lists = pd.Series(st_mr.index.astype(str), index=key_mr.values).groupby(level=0) \
        .apply(lambda x: ";".join(sorted(x)))
    samp["mrna_gsms"] = samp["sample"].map(gsm_lists)
    qc = pd.concat([qc_flags(mi_out, "mirna"), qc_flags(mr_out, "mrna")], axis=1)
    samp = samp.set_index("sample").join(qc).reset_index()
    fl = samp[samp["mirna_qc_flag"] | samp["mrna_qc_flag"]]
    say(f"  aligned samples: {len(keys)} ({(samp.tissue == 'tumor').sum()} tumor, "
        f"{(samp.tissue == 'normal').sum()} normal; {samp.patient.nunique()} patients)")
    say(f"  QC: samples flagged (NOT removed): {len(fl)}")
    for _, r in fl.iterrows():
        say(f"    {r['sample']}: miRNA flag {r['mirna_qc_flag']}, mRNA flag {r['mrna_qc_flag']}")

    mi_out.to_parquet(os.path.join(OUT, "gse22058_mirna.parquet"))
    mr_out.to_parquet(os.path.join(OUT, "gse22058_mrna_log2.parquet"))
    choice.sort_values("probe", kind="mergesort").to_csv(
        os.path.join(OUT, "gse22058_mrna_probe_choice.csv"), index=False)
    samp.to_csv(os.path.join(OUT, "gse22058_samples.csv"), index=False)
    return mi_out, mr_out, retrieval, plat_date


# ================================================================== main
def manifest(gpl_retrieval, gpl_date):
    rows = []
    for key, p in list(INPUTS.items()) + [("gpl6793", GPL6793_PATH)]:
        rows.append({"role": "input", "name": key, "path": p, "size_bytes": str(os.path.getsize(p)),
                     "sha256": sha256(p),
                     "note": (f"source {GPL6793_URL}; retrieval {gpl_retrieval}; last update {gpl_date}"
                              if key == "gpl6793" else "")})
    for f in sorted(os.listdir(OUT)):
        p = os.path.join(OUT, f)
        if f.endswith((".parquet", ".csv")) and f != "manifest.csv":
            rows.append({"role": "output", "name": f, "path": p, "size_bytes": str(os.path.getsize(p)),
                         "sha256": sha256(p), "note": ""})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "manifest.csv"), index=False)


def main():
    for k, p in INPUTS.items():
        if not os.path.exists(p):
            sys.exit(f"Missing {p}. Run the earlier scripts first.")
    say(f"Normalization run {dt.datetime.now().isoformat(timespec='seconds')}")
    feat, gfeat, log_mr = tcga()
    tcga_symbols = set(gfeat["gene_name"].dropna())
    gmi, gmr, gpl_ret, gpl_date = gse(tcga_symbols)

    header("3. CROSS-DATASET SUMMARY")
    tcga_kept_names = set(gfeat.loc[gfeat[f"pass_cpm{MRNA_CPM_MIN}"], "gene_name"])
    say(f"  genes kept in TCGA and measured in GSE22058: {len(tcga_kept_names & set(gmr.index))}")
    for thr in MIRNA_CPM_THRESHOLDS:
        s = set(feat.index[feat[f"pass_cpm{thr}"]])
        say(f"  TCGA miRNAs at CPM>={thr}: {len(s)}; also in eligible GSE22058 set: {len(s & set(gmi.index))}")
    say("\nPROVISIONAL choices to confirm in the locked analysis plan:")
    say(f"  - mRNA filter CPM>={MRNA_CPM_MIN} in >=50% tumor and normal")
    say("  - miRNA filter (CPM 1 / 10 / 100 flags provided; none applied to the saved matrix)")
    say("  - GSE22058 multi-probe genes: highest-mean probe kept")
    say("  - near-duplicate TCGA miRNA features (identical sequences) flagged, not removed")
    say("  - QC-flagged samples reported, not removed")
    manifest(gpl_ret, gpl_date)
    say(f"\nSaved results in {OUT}")
    _log.close()


if __name__ == "__main__":
    main()

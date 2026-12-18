"""
Build miRNA -> target gene tables from TargetScan 8.0 and miRTarBase (workflow step 3b).

Evidence sources
  TargetScan 8.0 (predictions; seed matches in 3' UTRs)
    - Predicted_Targets_Context_Scores: every human site, with UTR position,
      site type and context++ score (conserved and non-conserved sites)
    - Predicted_Targets_Info + miR_Family_Info: conserved sites (for conserved families)
  miRTarBase (experimentally validated interactions)
    - "strong" = supported by reporter assay, Western blot or qPCR (miRTarBase's
      own strong-evidence definition); otherwise "weak"

Identifiers
  miRNAs -> MIMAT via miRBase names in data/mapping/mature.fa (TargetScan's
  miR_Family_Info also lists accessions). Genes -> TCGA Ensembl IDs (version removed),
  falling back to gene symbol for miRTarBase.

Scope of the saved tables (to keep them small): miRNAs expressed in TCGA-LIHC
(CPM>=1) and genes expressed in TCGA-LIHC (the 12,407 kept genes).

This script only builds evidence tables. Which evidence tier counts as a
"shared target" is decided in the (pilot/locked) analysis plan.

Downloads (once, cached in data/targets/): roughly 100-300 MB. If a download is
blocked, the script tells you which file to save from your browser.

Outputs (data/targets/):
  targetscan_sites.parquet     one row per predicted site (mimat, gene, position, type, score, conserved)
  mirtarbase_human.csv         validated interactions mapped to MIMAT / Ensembl
  target_evidence.parquet      one row per miRNA-gene pair with all evidence columns
  shared_target_summary.csv    for candidate miRNA sets: how many pairs share targets per tier
  manifest.csv                 inputs with source, size, SHA-256
  targets_report.txt           everything printed on screen
"""

import datetime as dt
import hashlib
import io
import os
import re
import sys
import zipfile
from itertools import combinations

import numpy as np
import pandas as pd
import requests

OUT = os.path.join("data", "targets")
NORM = os.path.join("data", "normalized")
MAP = os.path.join("data", "mapping")
os.makedirs(OUT, exist_ok=True)

TS_BASE = "https://www.targetscan.org/vert_80/vert_80_data_download/"
TS_FILES = {
    "family": "miR_Family_Info.txt.zip",
    "conserved": "Predicted_Targets_Info.default_predictions.txt.zip",
    "context": "Predicted_Targets_Context_Scores.default_predictions.txt.zip",
}
MTB_URLS = [
    "https://mirtarbase.cuhk.edu.cn/~miRTarBase/miRTarBase_2025/cache/download/10.0/hsa_MTI.csv",
    "https://mirtarbase.cuhk.edu.cn/~miRTarBase/miRTarBase_2025/cache/download/10.0/hsa_MTI.xlsx",
    "https://mirtarbase.cuhk.edu.cn/~miRTarBase/miRTarBase_2022/cache/download/9.0/hsa_MTI.xlsx",
]
HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
                         "(KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
STRONG_EXPERIMENTS = re.compile(r"reporter|western|qpcr|qrt-pcr|rt-qpcr|quantitative pcr", re.I)
HUMAN = 9606
CHUNK = 500_000

_log = None
PROV = {}


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t)
    if _log:
        _log.write(t + "\n")


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


# ------------------------------------------------------------------ downloads
def fetch(urls, dest, browser_hint):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        say(f"  using CACHED {dest} (not downloaded this run)")
        PROV.setdefault(dest, ("cached; expected source " + urls[0], "unknown (cached)"))
        return dest
    for url in urls:
        try:
            say(f"  downloading {url} ...")
            with requests.get(url, headers=HEADERS, stream=True, timeout=(30, 900)) as r:
                if r.status_code != 200:
                    say(f"    HTTP {r.status_code}")
                    continue
                with open(dest + ".part", "wb") as f:
                    for c in r.iter_content(1 << 20):
                        f.write(c)
            with open(dest + ".part", "rb") as f:
                head = f.read(200).lower()
            if head.lstrip().startswith((b"<!doctype", b"<html")):
                os.remove(dest + ".part")
                say("    got a web page instead of the file")
                continue
            os.replace(dest + ".part", dest)
            PROV[dest] = (url, dt.datetime.now().isoformat(timespec="seconds"))
            say("    DOWNLOADED")
            return dest
        except requests.RequestException as e:
            say(f"    {type(e).__name__}")
    sys.exit(f"\nCould not download {os.path.basename(dest)} automatically.\n{browser_hint}\n"
             f"Save it as: {os.path.abspath(dest)}\nThen run this script again.")


def open_table(path):
    """Return a text stream for a .zip (first .txt inside) or plain text file."""
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        name = next(n for n in z.namelist() if n.endswith(".txt"))
        return io.TextIOWrapper(z.open(name), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def find_col(cols, *patterns):
    for p in patterns:
        for c in cols:
            if re.fullmatch(p, c.strip(), flags=re.I):
                return c
    for p in patterns:
        for c in cols:
            if re.search(p, c, flags=re.I):
                return c
    raise KeyError(f"none of {patterns} found in columns {list(cols)}")


# ------------------------------------------------------------------ references
def load_references():
    feats = pd.read_csv(os.path.join(NORM, "tcga_mirna_features.csv"), index_col="mimat")
    genes = pd.read_csv(os.path.join(NORM, "tcga_mrna_features.csv"), index_col="gene_id")
    genes = genes[genes["pass_cpm1"]].copy()
    genes["ens"] = genes.index.str.split(".").str[0]
    name_to_mimat = {}
    with open(os.path.join(MAP, "mature.fa"), encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">hsa-"):
                p = line[1:].split()
                if len(p) > 1:
                    name_to_mimat[p[0].lower()] = p[1]
    mirnas = set(feats.index[feats["pass_cpm1"]])
    say(f"  TCGA-expressed miRNAs (CPM>=1): {len(mirnas)}; expressed genes: {len(genes)}")
    return feats, genes, name_to_mimat, mirnas


# ------------------------------------------------------------------ TargetScan
def targetscan(name_to_mimat, mirnas, genes):
    header("1. TargetScan 8.0")
    hint = (f"Open {TS_BASE} in a browser (or the TargetScan 'Data download' page for release 8.0)\n"
            "and save the named .zip file.")
    paths = {k: fetch([TS_BASE + f], os.path.join(OUT, f), hint) for k, f in TS_FILES.items()}
    ens_ok = set(genes["ens"])
    ens_to_id = dict(zip(genes["ens"], genes.index))

    # family -> MIMATs (human)
    fam = pd.read_csv(open_table(paths["family"]), sep="\t")
    say(f"  miR_Family_Info columns: {list(fam.columns)}")
    c_fam = find_col(fam.columns, r"miR family")
    c_sp = find_col(fam.columns, r"Species ID")
    c_acc = find_col(fam.columns, r"MiRBase Accession")
    c_cons = find_col(fam.columns, r"Family Conservation\??")
    fam = fam[fam[c_sp] == HUMAN]
    fam_to_mimat = fam.groupby(c_fam)[c_acc].apply(lambda s: sorted(set(s.dropna()))).to_dict()
    say(f"  human families: {len(fam_to_mimat)}; conservation levels: "
        f"{fam[c_cons].value_counts().to_dict()}")

    # conserved sites (default predictions, human rows)
    cons_rows = []
    reader = pd.read_csv(open_table(paths["conserved"]), sep="\t", chunksize=CHUNK)
    for i, ch in enumerate(reader):
        if i == 0:
            say(f"  Predicted_Targets_Info columns: {list(ch.columns)}")
            cf = find_col(ch.columns, r"miR Family")
            cg = find_col(ch.columns, r"Gene ID")
            csp = find_col(ch.columns, r"Species ID")
            cst = find_col(ch.columns, r"UTR[_ ]start")
        ch = ch[ch[csp] == HUMAN]
        ch = ch.assign(ens=ch[cg].astype(str).str.split(".").str[0])
        ch = ch[ch["ens"].isin(ens_ok)]
        for f, sub in ch.groupby(cf):
            for m in fam_to_mimat.get(f, []):
                if m in mirnas:
                    cons_rows.append(pd.DataFrame({"mimat": m, "ens": sub["ens"].values,
                                                   "utr_start": sub[cst].values}))
    cons = pd.concat(cons_rows).drop_duplicates() if cons_rows else pd.DataFrame(columns=["mimat", "ens", "utr_start"])
    cons_keys = set(zip(cons["mimat"], cons["ens"], cons["utr_start"]))
    say(f"  conserved human sites kept (expressed miRNAs x expressed genes): {len(cons):,}")

    # all sites with context++ scores
    rows, unmapped = [], set()
    reader = pd.read_csv(open_table(paths["context"]), sep="\t", chunksize=CHUNK, low_memory=False)
    for i, ch in enumerate(reader):
        if i == 0:
            say(f"  Context_Scores columns: {list(ch.columns)}")
            cg = find_col(ch.columns, r"Gene ID")
            csym = find_col(ch.columns, r"Gene Symbol")
            ctax = find_col(ch.columns, r"Gene Tax ID", r"Species ID")
            cmir = find_col(ch.columns, r"miRNA")
            ctype = find_col(ch.columns, r"Site Type")
            cst = find_col(ch.columns, r"UTR[_ ]start")
            cen = find_col(ch.columns, r"UTR[_ ]end")
            cscore = find_col(ch.columns, r"context\+\+ score")
        ch = ch[ch[ctax] == HUMAN]
        ens = ch[cg].astype(str).str.split(".").str[0]
        mim = ch[cmir].astype(str).str.lower().map(name_to_mimat)
        unmapped |= set(ch.loc[mim.isna(), cmir].astype(str).unique())
        keep = ens.isin(ens_ok) & mim.isin(mirnas)
        if keep.any():
            rows.append(pd.DataFrame({
                "mimat": mim[keep].values, "ens": ens[keep].values,
                "symbol": ch.loc[keep, csym].values, "site_type": ch.loc[keep, ctype].values,
                "utr_start": ch.loc[keep, cst].values, "utr_end": ch.loc[keep, cen].values,
                "context_score": pd.to_numeric(ch.loc[keep, cscore], errors="coerce").values,
            }))
    sites = pd.concat(rows, ignore_index=True)
    sites["conserved"] = [k in cons_keys for k in zip(sites["mimat"], sites["ens"], sites["utr_start"])]
    sites["gene_id"] = sites["ens"].map(ens_to_id)
    say(f"  human sites kept: {len(sites):,} ({int(sites['conserved'].sum()):,} conserved)")
    say(f"  TargetScan miRNA names not found in mature.fa: {len(unmapped)} "
        "(other species or retired names; expected)")
    sites = sites.sort_values(["mimat", "gene_id", "utr_start"], kind="mergesort")
    sites.to_parquet(os.path.join(OUT, "targetscan_sites.parquet"), index=False)
    return sites


# ------------------------------------------------------------------ miRTarBase
def mirtarbase(name_to_mimat, mirnas, genes):
    header("2. miRTarBase (validated interactions)")
    for ext in ("csv", "xlsx"):
        p = os.path.join(OUT, f"hsa_MTI.{ext}")
        if os.path.exists(p):
            path = fetch([p], p, "")
            break
    else:
        hint = ("Open https://mirtarbase.cuhk.edu.cn/~miRTarBase/miRTarBase_2025 in a browser,\n"
                "go to Download, and save the HUMAN (hsa) MTI file (CSV or XLSX).\n"
                f"Save it into {os.path.abspath(OUT)} named hsa_MTI.csv or hsa_MTI.xlsx.")
        path = None
        for url in MTB_URLS:
            dest = os.path.join(OUT, "hsa_MTI." + url.rsplit(".", 1)[1])
            try:
                path = fetch([url], dest, hint)
                break
            except SystemExit:
                continue
        if path is None:
            say("\n  miRTarBase NOT AVAILABLE (automatic download failed; site unreachable or certificate error).")
            say("  Continuing with TargetScan only. Tier A (validated + predicted) cannot be built and is marked")
            say("  unavailable; tiers B and C use TargetScan only. To add miRTarBase later:")
            for line in hint.splitlines():
                say("    " + line)
            say("    Then rerun this script; everything is rebuilt and tier A is filled in.")
            PROV["miRTarBase"] = ("NOT AVAILABLE", dt.datetime.now().isoformat(timespec="seconds"))
            return None
    if path.endswith(".xlsx"):
        try:
            mtb = pd.read_excel(path)
        except ImportError:
            sys.exit("Reading .xlsx needs openpyxl. Run:  pip install openpyxl   then rerun.")
        n_rows = len(mtb)
        cols = list(mtb.columns)
    else:
        # large (all-species) CSV: read in chunks, keep only needed columns and human rows
        cols = list(pd.read_csv(path, nrows=0, encoding="utf-8", encoding_errors="replace").columns)
    say(f"  file: {os.path.basename(path)} ({os.path.getsize(path) / 1e6:,.0f} MB); columns: {cols}")
    cm = find_col(cols, r"miRNA")
    csp = find_col(cols, r"Species \(miRNA\)", r"Species")
    cg = find_col(cols, r"Target Gene")
    cexp = find_col(cols, r"Experiments?")
    csup = find_col(cols, r"Support Type")
    cpm = find_col(cols, r"References \(PMID\)", r"PMID")
    keep = [cm, csp, cg, cexp, csup, cpm]
    def is_human(df):
        # Release 11 labels species differently from earlier releases; accept any human label,
        # or a human miRNA name prefix (hsa-)
        sp = df[csp].astype(str).str.strip()
        return sp.str.contains(r"sapiens|human|^hsa$|^9606$", case=False, regex=True) | \
            df[cm].astype(str).str.lower().str.startswith("hsa-")

    species_counts = {}
    if path.endswith(".xlsx"):
        mtb = mtb[keep]
        species_counts = mtb[csp].astype(str).value_counts().to_dict()
        mtb = mtb[is_human(mtb)]
    else:
        parts, n_rows = [], 0
        for ch in pd.read_csv(path, usecols=keep, dtype=str, chunksize=CHUNK, encoding="utf-8", encoding_errors="replace"):
            n_rows += len(ch)
            for k, v in ch[csp].astype(str).value_counts().items():
                species_counts[k] = species_counts.get(k, 0) + v
            parts.append(ch[is_human(ch)])
        mtb = pd.concat(parts, ignore_index=True)
    top = sorted(species_counts.items(), key=lambda kv: -kv[1])[:6]
    say(f"  most common values in '{csp}': {top}")
    say(f"  example miRNA names: {list(pd.Series(mtb[cm] if len(mtb) else []).head(3))}")
    say(f"  rows in file: {n_rows:,}; human rows: {len(mtb):,}")
    if len(mtb) == 0:
        sys.exit("\nNo human rows recognised in the miRTarBase file. Send the two lines above "
                 "(species values and example names) so the filter can be fixed.")
    sym_to_id = genes.reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]
    out = pd.DataFrame({
        "mirna_name": mtb[cm].astype(str),
        "mimat": mtb[cm].astype(str).str.lower().map(name_to_mimat),
        "symbol": mtb[cg].astype(str),
        "experiments": mtb[cexp].astype(str),
        "support_type": mtb[csup].astype(str),
        "pmid": mtb[cpm].astype(str),
    })
    out["gene_id"] = out["symbol"].map(sym_to_id)
    out["strong"] = out["experiments"].str.contains(STRONG_EXPERIMENTS)
    say(f"  human rows: {len(out):,}; miRNA names mapped to MIMAT: {out['mimat'].notna().mean():.0%}; "
        f"target symbols mapped to expressed TCGA genes: {out['gene_id'].notna().mean():.0%}")
    out = out[out["mimat"].isin(mirnas) & out["gene_id"].notna()]
    say(f"  kept (expressed miRNAs x expressed genes): {len(out):,} rows; "
        f"{out[['mimat', 'gene_id']].drop_duplicates().shape[0]:,} unique pairs; "
        f"strong-evidence pairs: {out.loc[out['strong'], ['mimat', 'gene_id']].drop_duplicates().shape[0]:,}")
    out.sort_values(["mimat", "gene_id", "pmid"], kind="mergesort").to_csv(
        os.path.join(OUT, "mirtarbase_human.csv"), index=False)
    return out


# ------------------------------------------------------------------ combine
def combine(sites, mtb, genes):
    header("3. COMBINED miRNA-GENE EVIDENCE")
    if mtb is None:
        say("  NOTE: miRTarBase unavailable -> tier A not computed (column left empty/NA); "
            "tier C = any TargetScan site only.")
        mtb = pd.DataFrame({"mimat": pd.Series(dtype=str), "gene_id": pd.Series(dtype=str),
                            "strong": pd.Series(dtype=bool), "pmid": pd.Series(dtype=str)})
        mtb_missing = True
    else:
        mtb_missing = False
    g = sites.groupby(["mimat", "gene_id"]).agg(
        ts_sites=("utr_start", "size"),
        ts_conserved_sites=("conserved", "sum"),
        ts_best_context=("context_score", "min"),
    ).reset_index()
    m = mtb.groupby(["mimat", "gene_id"]).agg(
        mtb_any=("strong", "size"), mtb_strong=("strong", "any"),
        mtb_n_papers=("pmid", "nunique")).reset_index()
    m["mtb_any"] = True
    ev = g.merge(m, on=["mimat", "gene_id"], how="outer")
    ev["ts_sites"] = ev["ts_sites"].fillna(0).astype(int)
    ev["ts_conserved_sites"] = ev["ts_conserved_sites"].fillna(0).astype(int)
    ev["mtb_any"] = ev["mtb_any"].fillna(False).astype(bool)
    ev["mtb_strong"] = ev["mtb_strong"].fillna(False).astype(bool)
    ev["mtb_n_papers"] = ev["mtb_n_papers"].fillna(0).astype(int)
    ev["symbol"] = ev["gene_id"].map(genes["gene_name"])
    ev["tier_A_validated_and_predicted"] = (ev["mtb_strong"] & (ev["ts_sites"] > 0)).astype("boolean")
    if mtb_missing:
        ev["tier_A_validated_and_predicted"] = pd.array([pd.NA] * len(ev), dtype="boolean")
    ev["tier_B_conserved_prediction"] = ev["ts_conserved_sites"] > 0
    ev["tier_C_any_prediction_or_validation"] = (ev["ts_sites"] > 0) | ev["mtb_any"]
    ev = ev.sort_values(["mimat", "gene_id"], kind="mergesort").reset_index(drop=True)
    ev.to_parquet(os.path.join(OUT, "target_evidence.parquet"), index=False)
    for t in ["tier_A_validated_and_predicted", "tier_B_conserved_prediction",
              "tier_C_any_prediction_or_validation"]:
        if ev[t].isna().all():
            say(f"  {t}: NOT AVAILABLE (needs miRTarBase)")
            continue
        say(f"  {t}: {int(ev[t].sum()):,} miRNA-gene pairs; "
            f"{ev.loc[ev[t], 'mimat'].nunique()} miRNAs; {ev.loc[ev[t], 'gene_id'].nunique():,} genes")
    return ev


def shared_summary(ev, feats):
    header("4. SHARED TARGETS FOR CANDIDATE miRNA SETS (sizes the pilot)")
    elig = set()
    p = os.path.join(MAP, "probe_eligibility.csv")
    if os.path.exists(p):
        e = pd.read_csv(p)
        elig = set(e.loc[e["primary_eligible"], "matched_mimat"])
    near_dup = set(feats.index[feats["shares_sequence_with"].fillna("") != ""])
    sets = {
        "CPM>=10 (discovery)": set(feats.index[feats["pass_cpm10"]]) - near_dup,
        "CPM>=10 and validatable in GSE22058": (set(feats.index[feats["pass_cpm10"]]) & elig) - near_dup,
    }
    rows = []
    for tier in ["tier_A_validated_and_predicted", "tier_B_conserved_prediction"]:
        if ev[tier].isna().all():
            say(f"  {tier}: NOT AVAILABLE (needs miRTarBase)")
            continue
        tg = ev[ev[tier].fillna(False).astype(bool)].groupby("mimat")["gene_id"].apply(set).to_dict()
        for label, s in sets.items():
            s = sorted(m for m in s if m in tg)
            n_pairs, n_trip = 0, 0
            for a, b in combinations(s, 2):
                k = len(tg[a] & tg[b])
                if k:
                    n_pairs += 1
                    n_trip += k
            rows.append({"tier": tier, "mirna_set": label, "mirnas_with_targets": len(s),
                         "pairs_sharing_>=1_target": n_pairs, "pair_target_combinations": n_trip})
            say(f"  {tier} | {label}: {len(s)} miRNAs with targets; "
                f"{n_pairs:,} pairs share >=1 target; {n_trip:,} pair-target combinations")
    say("  (near-duplicate identical-sequence miRNAs excluded from these counts)")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "shared_target_summary.csv"), index=False)


def manifest():
    rows = []
    if "miRTarBase" in PROV:
        rows.append({"file": "hsa_MTI (miRTarBase)", "source": "NOT AVAILABLE",
                     "retrieval": PROV["miRTarBase"][1], "size_bytes": "", "sha256": ""})
    for f in sorted(os.listdir(OUT)):
        p = os.path.join(OUT, f)
        if f in ("manifest.csv", "targets_report.txt") or f.endswith(".part"):
            continue
        src, ret = PROV.get(p, ("output of build_targets.py", ""))
        rows.append({"file": p, "source": src, "retrieval": ret,
                     "size_bytes": str(os.path.getsize(p)), "sha256": sha256(p)})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "manifest.csv"), index=False)


def main():
    global _log
    _log = open(os.path.join(OUT, "targets_report.txt"), "w", encoding="utf-8")
    for p in (os.path.join(NORM, "tcga_mirna_features.csv"), os.path.join(NORM, "tcga_mrna_features.csv"),
              os.path.join(MAP, "mature.fa")):
        if not os.path.exists(p):
            sys.exit(f"Missing {p}. Run the earlier scripts first.")
    say(f"Target database build {dt.datetime.now().isoformat(timespec='seconds')}")
    say("Releases: TargetScan 8.0 (vert_80); miRTarBase version = whichever file is used (see manifest)")
    feats, genes, name_to_mimat, mirnas = load_references()
    sites = targetscan(name_to_mimat, mirnas, genes)
    mtb = mirtarbase(name_to_mimat, mirnas, genes)
    ev = combine(sites, mtb, genes)
    shared_summary(ev, feats)
    manifest()
    say(f"\nSaved results in {OUT}")
    _log.close()


if __name__ == "__main__":
    main()

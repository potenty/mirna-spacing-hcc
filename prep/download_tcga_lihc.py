"""
Download and assemble TCGA-LIHC expression data for the miRNA-miRNA project.

Uses mirna_files.csv and mrna_files.csv from feasibility_screen.py (run that
first), plus a fresh GDC query for miRNA isoform files.

Three data types are downloaded for every LIHC tumor / normal sample that has
all three:
  - miRNA expression (precursor level, e.g. hsa-mir-21)
  - miRNA isoform expression -> summed to MATURE miRNAs (e.g. MIMAT0000076 = miR-21-5p)
  - mRNA expression (STAR counts: raw counts + TPM)

Outputs (data/tcga_lihc/):
  raw/...                         downloaded files (kept so reruns skip them)
  samples.csv                     one row per sample: barcode, patient, tumor/normal, file IDs
  mirna_mature_counts.parquet     mature miRNA (MIMAT ID) x sample, raw read counts
  mirna_precursor_counts.parquet  precursor miRNA x sample, raw read counts
  mrna_counts.parquet             gene x sample, raw counts (unstranded)
  mrna_tpm.parquet                gene x sample, TPM
  gene_info.csv                   gene_id, gene_name, gene_type

Download size: roughly 1-2 GB. Reruns skip files already downloaded.
"""

import io
import os
import tarfile

import numpy as np
import pandas as pd
import requests

PROJECT = "TCGA-LIHC"
FILES_API = "https://api.gdc.cancer.gov/files"
DATA_API = "https://api.gdc.cancer.gov/data"
OUT = os.path.join("data", "tcga_lihc")
RAW = os.path.join(OUT, "raw")
BATCH = 40

TISSUE = {"Primary Tumor": "tumor", "Solid Tissue Normal": "normal"}


# ---------------------------------------------------------------- file lists

def load_feasibility_list(path):
    if not os.path.exists(path):
        raise SystemExit(f"{path} not found - run feasibility_screen.py first.")
    df = pd.read_csv(path)
    return df[(df["project"] == PROJECT) & (df["sample_type"].isin(TISSUE))]


def query_isoform_files():
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": [PROJECT]}},
            {"op": "in", "content": {"field": "data_type", "value": ["Isoform Expression Quantification"]}},
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["BCGSC miRNA Profiling"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
        ],
    }
    payload = {
        "filters": filters,
        "fields": "file_id,file_name,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type",
        "format": "JSON",
        "size": 5000,
    }
    resp = requests.post(FILES_API, json=payload, timeout=180)
    resp.raise_for_status()
    rows = []
    for hit in resp.json()["data"]["hits"]:
        for case in hit.get("cases", []):
            for s in case.get("samples", []):
                rows.append({
                    "file_id": hit["file_id"], "file_name": hit.get("file_name"),
                    "case": case.get("submitter_id"), "sample": s.get("submitter_id"),
                    "sample_type": s.get("sample_type"),
                })
    df = pd.DataFrame(rows)
    return df[df["sample_type"].isin(TISSUE)]


def one_file_per_sample(df, label):
    """If a sample has several files (aliquots), keep one, deterministically."""
    df = df.sort_values(["sample", "file_id"])
    dups = df["sample"].duplicated(keep="first")
    if dups.any():
        print(f"  {label}: {int(dups.sum())} extra file(s) for repeated samples; keeping the first")
    return df[~dups].set_index("sample")["file_id"]


# ---------------------------------------------------------------- downloading

def local_path(kind, file_id):
    return os.path.join(RAW, kind, f"{file_id}.tsv")


def download(kind, file_ids):
    os.makedirs(os.path.join(RAW, kind), exist_ok=True)
    todo = [f for f in file_ids if not os.path.exists(local_path(kind, f))]
    print(f"  {kind}: {len(file_ids) - len(todo)} already downloaded, {len(todo)} to fetch")
    for i in range(0, len(todo), BATCH):
        batch = todo[i:i + BATCH]
        resp = requests.post(DATA_API, json={"ids": batch}, timeout=900)
        resp.raise_for_status()
        if len(batch) == 1:
            with open(local_path(kind, batch[0]), "wb") as f:
                f.write(resp.content)
        else:
            wanted = set(batch)
            with tarfile.open(fileobj=io.BytesIO(resp.content), mode="r:gz") as tar:
                for member in tar.getmembers():
                    if not member.isfile():
                        continue
                    # Members look like "<file_id>/<file_name>"; save under our own name only
                    fid = member.name.split("/")[0]
                    if fid not in wanted:
                        continue
                    data = tar.extractfile(member).read()
                    with open(local_path(kind, fid), "wb") as f:
                        f.write(data)
        print(f"    fetched {min(i + BATCH, len(todo))}/{len(todo)}")
    missing = [f for f in file_ids if not os.path.exists(local_path(kind, f))]
    if missing:
        raise SystemExit(f"{len(missing)} {kind} file(s) failed to download; rerun the script.")


# ---------------------------------------------------------------- parsing

def read_precursor(path):
    df = pd.read_csv(path, sep="\t")
    return df.set_index("miRNA_ID")["read_count"]


def read_mature(path):
    df = pd.read_csv(path, sep="\t")
    df = df[df["miRNA_region"].astype(str).str.startswith("mature")]
    mimat = df["miRNA_region"].str.split(",").str[1].rename("mimat")
    return df.groupby(mimat)["read_count"].sum()


def build_mirna_matrix(sample_to_file, kind, reader):
    cols = {s: reader(local_path(kind, f)) for s, f in sample_to_file.items()}
    mat = pd.DataFrame(cols).fillna(0).astype(np.int32)
    return mat.sort_index()


def build_mrna(sample_to_file):
    counts, tpm, gene_info, gene_ids = {}, {}, None, None
    for n, (s, f) in enumerate(sample_to_file.items(), 1):
        df = pd.read_csv(local_path("mrna", f), sep="\t", comment="#")
        df = df[~df["gene_id"].str.startswith("N_")]
        if gene_ids is None:
            gene_ids = df["gene_id"].to_numpy()
            gene_info = df[["gene_id", "gene_name", "gene_type"]].reset_index(drop=True)
        elif not np.array_equal(gene_ids, df["gene_id"].to_numpy()):
            raise SystemExit(f"Gene order differs in file {f}; cannot assemble matrix safely.")
        counts[s] = df["unstranded"].to_numpy(dtype=np.int32)
        tpm[s] = df["tpm_unstranded"].to_numpy(dtype=np.float32)
        if n % 50 == 0:
            print(f"    parsed {n}/{len(sample_to_file)} mRNA files")
    counts = pd.DataFrame(counts, index=gene_ids)
    tpm = pd.DataFrame(tpm, index=gene_ids)
    return counts, tpm, gene_info


# ---------------------------------------------------------------- main

def main():
    os.makedirs(OUT, exist_ok=True)

    print("Collecting file lists...")
    mi = load_feasibility_list("mirna_files.csv")
    mr = load_feasibility_list("mrna_files.csv")
    iso = query_isoform_files()

    mi_map = one_file_per_sample(mi, "miRNA")
    mr_map = one_file_per_sample(mr, "mRNA")
    iso_map = one_file_per_sample(iso, "isoform")

    samples = sorted(set(mi_map.index) & set(mr_map.index) & set(iso_map.index))
    info = (
        pd.concat([mi, mr, iso])[["sample", "case", "sample_type"]]
        .drop_duplicates("sample").set_index("sample").loc[samples]
    )
    sheet = pd.DataFrame({
        "sample": samples,
        "patient": info["case"].to_numpy(),
        "tissue": info["sample_type"].map(TISSUE).to_numpy(),
        "mirna_file": mi_map.loc[samples].to_numpy(),
        "isoform_file": iso_map.loc[samples].to_numpy(),
        "mrna_file": mr_map.loc[samples].to_numpy(),
    })
    sheet.to_csv(os.path.join(OUT, "samples.csv"), index=False)

    n_t = int((sheet["tissue"] == "tumor").sum())
    n_n = int((sheet["tissue"] == "normal").sum())
    paired = sheet.groupby("patient")["tissue"].apply(set)
    n_pairs = int(sum({"tumor", "normal"} <= s for s in paired))
    print(f"\nSamples with all three data types: {len(sheet)} ({n_t} tumor, {n_n} normal)")
    print(f"Patients with matched tumor + normal: {n_pairs}\n")

    print("Downloading (reruns skip finished files)...")
    download("mirna", sheet["mirna_file"].tolist())
    download("isoform", sheet["isoform_file"].tolist())
    download("mrna", sheet["mrna_file"].tolist())

    print("\nBuilding matrices...")
    s2mi = dict(zip(sheet["sample"], sheet["mirna_file"]))
    s2iso = dict(zip(sheet["sample"], sheet["isoform_file"]))
    s2mr = dict(zip(sheet["sample"], sheet["mrna_file"]))

    precursor = build_mirna_matrix(s2mi, "mirna", read_precursor)
    mature = build_mirna_matrix(s2iso, "isoform", read_mature)
    counts, tpm, gene_info = build_mrna(s2mr)

    precursor.to_parquet(os.path.join(OUT, "mirna_precursor_counts.parquet"))
    mature.to_parquet(os.path.join(OUT, "mirna_mature_counts.parquet"))
    counts.to_parquet(os.path.join(OUT, "mrna_counts.parquet"))
    tpm.to_parquet(os.path.join(OUT, "mrna_tpm.parquet"))
    gene_info.to_csv(os.path.join(OUT, "gene_info.csv"), index=False)

    # Quick look at how many features are actually expressed
    def expressed(mat, min_count=10):
        return int(((mat >= min_count).mean(axis=1) >= 0.5).sum())

    print("\nSUMMARY")
    print(f"  Mature miRNAs measured:    {mature.shape[0]}  "
          f"(>=10 reads in at least half of samples: {expressed(mature)})")
    print(f"  Precursor miRNAs measured: {precursor.shape[0]}")
    print(f"  Genes measured:            {counts.shape[0]}  "
          f"(>=10 reads in at least half of samples: {expressed(counts)})")
    print(f"\nSaved everything in {OUT}")


if __name__ == "__main__":
    main()

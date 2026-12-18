"""
Data audit for the miRNA-miRNA project. Run AFTER download_tcga_lihc.py and
inspect_geo.py have finished.

Checks, for TCGA-LIHC:
  A. What a "sample" is: barcodes, sample-type codes, unique patients,
     patients contributing more than one sample of the same tissue
  B. Alignment: for every sample, the aliquot barcodes behind the miRNA,
     isoform and mRNA files (queried from GDC), and whether they share the
     same sample and RNA analyte
  C. Matrix integrity: same samples in every matrix, missing values, zeros,
     library sizes, how many features pass simple expression filters
Checks, for GSE22058:
  D. Patient / tissue structure, shared RNA IDs between miRNA and mRNA arrays,
     replicate samples, value ranges (raw intensities vs log ratios), probe IDs

Writes: data/audit/audit_report.txt  (everything printed is also saved here)
        data/audit/tcga_aliquots.csv
        data/audit/gse22058_pairs.csv
"""

import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
import requests

TCGA = os.path.join("data", "tcga_lihc")
GEO = os.path.join("data", "geo")
OUT = os.path.join("data", "audit")
FILES_API = "https://api.gdc.cancer.gov/files"

os.makedirs(OUT, exist_ok=True)
_report = open(os.path.join(OUT, "audit_report.txt"), "w", encoding="utf-8")


def say(*args):
    text = " ".join(str(a) for a in args)
    print(text)
    _report.write(text + "\n")


def header(title):
    say("\n" + "=" * 78)
    say(title)
    say("=" * 78)


def need(path):
    if not os.path.exists(path):
        sys.exit(f"Missing {path}. Finish the earlier scripts first.")


# --------------------------------------------------------------------- A
def audit_samples(sheet):
    header("A. WHAT IS A 'SAMPLE'? (TCGA-LIHC)")
    sheet = sheet.copy()
    sheet["type_code"] = sheet["sample"].str.split("-").str[3].str[:2]
    sheet["vial"] = sheet["sample"].str.split("-").str[3].str[2:]

    say(f"Rows in samples.csv:            {len(sheet)}")
    say(f"Unique sample barcodes:         {sheet['sample'].nunique()}")
    say(f"Unique patients:                {sheet['patient'].nunique()}")
    say("\nSample-type codes (01 = primary tumor, 11 = solid tissue normal):")
    for (code, tissue), n in sheet.groupby(["type_code", "tissue"]).size().items():
        say(f"  {code} ({tissue}): {n}")
    say(f"\nVial letters seen: {sorted(sheet['vial'].unique())}")

    per = sheet.groupby(["patient", "tissue"]).size()
    multi = per[per > 1]
    say(f"\nPatients with >1 sample of the SAME tissue: {len(multi)}")
    for (p, t), n in multi.items():
        bars = sheet.loc[(sheet.patient == p) & (sheet.tissue == t), "sample"].tolist()
        say(f"  {p} {t}: {bars}")

    tum_pat = set(sheet.loc[sheet.tissue == "tumor", "patient"])
    nor_pat = set(sheet.loc[sheet.tissue == "normal", "patient"])
    say(f"\nPatients with tumor:            {len(tum_pat)}")
    say(f"Patients with normal:           {len(nor_pat)}")
    say(f"Patients with BOTH (matched):   {len(tum_pat & nor_pat)}")
    say(f"Normal-only patients:           {sorted(nor_pat - tum_pat)}")
    return sheet


# --------------------------------------------------------------------- B
def query_aliquots(file_ids):
    rows = []
    for i in range(0, len(file_ids), 500):
        chunk = file_ids[i:i + 500]
        payload = {
            "filters": {"op": "in", "content": {"field": "file_id", "value": chunk}},
            "fields": "file_id,cases.samples.submitter_id,"
                      "cases.samples.portions.analytes.aliquots.submitter_id",
            "format": "JSON",
            "size": len(chunk),
        }
        r = requests.post(FILES_API, json=payload, timeout=180)
        r.raise_for_status()
        for hit in r.json()["data"]["hits"]:
            aliquots = []
            for c in hit.get("cases", []):
                for s in c.get("samples", []):
                    for p in s.get("portions", []):
                        for a in p.get("analytes", []):
                            for q in a.get("aliquots", []):
                                aliquots.append(q["submitter_id"])
            rows.append({"file_id": hit["file_id"], "aliquot": ";".join(sorted(set(aliquots)))})
    return pd.DataFrame(rows).set_index("file_id")["aliquot"]


def audit_alignment(sheet):
    header("B. ARE miRNA AND mRNA FROM THE SAME BIOLOGICAL SAMPLE?")
    ids = pd.concat([sheet["mirna_file"], sheet["isoform_file"], sheet["mrna_file"]]).unique().tolist()
    say(f"Querying GDC for aliquot barcodes of {len(ids)} files...")
    ali = query_aliquots(ids)

    tab = pd.DataFrame({
        "sample": sheet["sample"],
        "patient": sheet["patient"],
        "tissue": sheet["tissue"],
        "mirna_aliquot": sheet["mirna_file"].map(ali),
        "isoform_aliquot": sheet["isoform_file"].map(ali),
        "mrna_aliquot": sheet["mrna_file"].map(ali),
    })
    tab.to_csv(os.path.join(OUT, "tcga_aliquots.csv"), index=False)

    def sample_part(a):      # TCGA-XX-XXXX-01A
        return "-".join(str(a).split("-")[:4]) if isinstance(a, str) else None

    def analyte_part(a):     # TCGA-XX-XXXX-01A-11R  (sample + portion + analyte)
        return "-".join(str(a).split("-")[:5]) if isinstance(a, str) else None

    missing = tab[["mirna_aliquot", "isoform_aliquot", "mrna_aliquot"]].isna().any(axis=1).sum()
    multi = tab[["mirna_aliquot", "mrna_aliquot"]].apply(lambda c: c.str.contains(";", na=False)).any(axis=1).sum()
    same_mi_iso = (tab["mirna_aliquot"] == tab["isoform_aliquot"]).sum()
    same_sample = (tab["mirna_aliquot"].map(sample_part) == tab["mrna_aliquot"].map(sample_part)).sum()
    same_analyte = (tab["mirna_aliquot"].map(analyte_part) == tab["mrna_aliquot"].map(analyte_part)).sum()
    bad_sample = tab[tab["mirna_aliquot"].map(sample_part) != tab["sample"]]

    say(f"Files with no aliquot info:                          {missing}")
    say(f"Files linked to >1 aliquot:                          {multi}")
    say(f"miRNA and isoform files from the SAME aliquot:       {same_mi_iso} / {len(tab)}")
    say(f"miRNA and mRNA from the SAME tissue sample (vial):   {same_sample} / {len(tab)}")
    say(f"miRNA and mRNA from the SAME RNA extraction:         {same_analyte} / {len(tab)}")
    say(f"Rows whose miRNA aliquot doesn't match the sample:   {len(bad_sample)}")
    say("\nExamples:")
    for _, r in tab.head(3).iterrows():
        say(f"  {r['sample']}: miRNA {r['mirna_aliquot']} | mRNA {r['mrna_aliquot']}")
    say("\n(Different aliquots of the same sample are normal in TCGA: each assay")
    say(" gets its own tube of RNA. What matters is the same sample/vial.)")


# --------------------------------------------------------------------- C
def audit_matrices(sheet):
    header("C. MATRIX INTEGRITY (TCGA-LIHC)")
    mats = {
        "mature miRNA": pd.read_parquet(os.path.join(TCGA, "mirna_mature_counts.parquet")),
        "precursor miRNA": pd.read_parquet(os.path.join(TCGA, "mirna_precursor_counts.parquet")),
        "mRNA counts": pd.read_parquet(os.path.join(TCGA, "mrna_counts.parquet")),
    }
    expected = set(sheet["sample"])
    for name, m in mats.items():
        cols = set(m.columns)
        lib = m.sum(axis=0)
        say(f"\n{name}: {m.shape[0]} features x {m.shape[1]} samples")
        say(f"  samples match samples.csv exactly: {cols == expected}"
            f"  (missing {len(expected - cols)}, extra {len(cols - expected)})")
        say(f"  missing values (NaN):  {int(m.isna().sum().sum())}")
        say(f"  share of zero entries: {float((m == 0).mean().mean()):.1%}")
        say(f"  library size per sample: min {int(lib.min()):,}  median {int(lib.median()):,}  max {int(lib.max()):,}")
        low = lib[lib < 0.1 * lib.median()]
        if len(low):
            say(f"  samples with <10% of median library size: {list(low.index)}")

    mi = mats["mature miRNA"]
    tumor = sheet.loc[sheet.tissue == "tumor", "sample"]
    normal = sheet.loc[sheet.tissue == "normal", "sample"]
    cpm = mi / mi.sum(axis=0) * 1e6
    say("\nMature miRNAs passing a simple filter (CPM >= 1 in at least half of each group):")
    for thr in (1, 10, 100):
        keep = ((cpm[tumor] >= thr).mean(axis=1) >= 0.5) & ((cpm[normal] >= thr).mean(axis=1) >= 0.5)
        say(f"  CPM >= {thr:>3}: {int(keep.sum())}")
    top = cpm.mean(axis=1).sort_values(ascending=False)
    share = top.head(5).sum() / top.sum()
    say(f"\nTop 5 mature miRNAs account for {share:.0%} of all miRNA reads:")
    for k, v in top.head(5).items():
        say(f"  {k}: mean CPM {v:,.0f}")

    g = mats["mRNA counts"]
    gcpm = g / g.sum(axis=0) * 1e6
    keep_g = ((gcpm[tumor] >= 1).mean(axis=1) >= 0.5) & ((gcpm[normal] >= 1).mean(axis=1) >= 0.5)
    say(f"\nGenes with CPM >= 1 in at least half of tumor AND half of normal: {int(keep_g.sum())}")


# --------------------------------------------------------------------- D
def read_series_matrix(path):
    meta, rows, header_row, in_table = {}, [], None, False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = [p.strip('"') for p in line.split("\t")]
                if header_row is None:
                    header_row = parts
                else:
                    rows.append(parts)
            elif line.startswith("!Sample_"):
                parts = line.split("\t")
                key = parts[0][1:]
                k, i = key, 2
                while k in meta:
                    k = f"{key}_{i}"
                    i += 1
                meta[k] = [p.strip('"') for p in parts[1:]]
    table = pd.DataFrame(rows, columns=header_row).set_index("ID_REF")
    table = table.apply(pd.to_numeric, errors="coerce")
    return pd.DataFrame(meta), table


def audit_geo():
    header("D. CAN GSE22058 TEST THE SAME HYPOTHESIS?")
    files = {
        "miRNA (GPL10457)": os.path.join(GEO, "GSE22058-GPL10457_series_matrix.txt.gz"),
        "mRNA (GPL6793)": os.path.join(GEO, "GSE22058-GPL6793_series_matrix.txt.gz"),
    }
    parsed = {}
    for name, path in files.items():
        need(path)
        meta, table = read_series_matrix(path)
        parsed[name] = (meta, table)
        vals = table.to_numpy().ravel()
        vals = vals[~np.isnan(vals)]
        say(f"\n{name}: {table.shape[0]} probes x {table.shape[1]} samples")
        say(f"  missing values: {int(table.isna().sum().sum())}")
        say(f"  value range: min {vals.min():.3f}  median {np.median(vals):.3f}  max {vals.max():.3f}")
        say(f"  share of negative values: {(vals < 0).mean():.1%}")
        say(f"  first probe IDs: {list(table.index[:8])}")
        dp = [c for c in meta.columns if "data_processing" in c or "value_definition" in c]
        for c in dp[:2]:
            say(f"  {c}: {meta[c].iloc[0][:200]}")

    say("\nHow to read the value range: values centered near 0 with many negatives")
    say("usually mean LOG RATIOS against a reference pool; values all positive and")
    say("large (hundreds to thousands) usually mean raw intensities.")

    def tidy(meta):
        t = pd.DataFrame({
            "gsm": meta["Sample_geo_accession"],
            "title": meta["Sample_title"],
            "patient": meta["Sample_characteristics_ch1"].str.replace("individual:", "").str.strip(),
            "tissue": meta["Sample_characteristics_ch1_2"].map({
                "tissue: liver tumor": "tumor",
                "tissue: adjacent liver non-tumor": "normal"}),
        })
        t["rna_id"] = t["title"].str.extract(r"(RS-\d+)")
        return t

    mi = tidy(parsed["miRNA (GPL10457)"][0])
    mr = tidy(parsed["mRNA (GPL6793)"][0])
    pairs = mi.merge(mr, on=["patient", "tissue"], suffixes=("_mirna", "_mrna"))
    pairs["same_rna_id"] = pairs["rna_id_mirna"] == pairs["rna_id_mrna"]
    pairs.to_csv(os.path.join(OUT, "gse22058_pairs.csv"), index=False)

    one_to_one = pairs.groupby(["patient", "tissue"]).size()
    say(f"\nmiRNA samples: {len(mi)}  ({mi['patient'].nunique()} patients)")
    say(f"mRNA samples:  {len(mr)}  ({mr['patient'].nunique()} patients)")
    say(f"(patient, tissue) combinations with exactly one miRNA-mRNA match: {(one_to_one == 1).sum()}")
    exact = pairs.groupby(["patient", "tissue"])["same_rna_id"].any()
    say(f"(patient, tissue) where some mRNA sample has the SAME RNA ID as the miRNA sample: "
        f"{int(exact.sum())} / {len(exact)}")
    mism = exact[~exact]
    if len(mism):
        say(f"  without a shared RNA ID: {list(mism.index)[:10]}")
    reps = mr.groupby(["patient", "tissue"]).size()
    reps = reps[reps > 1]
    for (p, t), n in reps.items():
        same = pairs[(pairs.patient == p) & (pairs.tissue == t) & pairs.same_rna_id]
        say(f"  replicates: patient {p} {t} has {n} mRNA samples; "
            f"{len(same)} share the miRNA sample's RNA ID {same['rna_id_mrna'].tolist()}")


def main():
    need(os.path.join(TCGA, "samples.csv"))
    need(os.path.join(TCGA, "mirna_mature_counts.parquet"))
    sheet = pd.read_csv(os.path.join(TCGA, "samples.csv"))
    sheet = audit_samples(sheet)
    audit_alignment(sheet)
    audit_matrices(sheet)
    audit_geo()
    say(f"\nFull report saved to {os.path.join(OUT, 'audit_report.txt')}")
    _report.close()


if __name__ == "__main__":
    main()

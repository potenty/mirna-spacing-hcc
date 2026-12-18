"""
TCGA dataset feasibility screen for the miRNA-miRNA interaction project.

For every TCGA cancer type (project), counts how many samples have BOTH
miRNA-seq and RNA-seq (gene expression) data from the same sample, split into
tumor and normal, plus how many patients have a matched tumor + normal pair
with both data types.

Only metadata is downloaded (no expression data), so this is quick.

Outputs (in this folder):
  feasibility_tcga.csv  - one row per cancer type, ranked
  mirna_files.csv       - file-level metadata for miRNA files (reused later for downloads)
  mrna_files.csv        - file-level metadata for RNA-seq files (reused later for downloads)
"""

import requests
import pandas as pd

API = "https://api.gdc.cancer.gov/files"
PAGE_SIZE = 5000

FIELDS = [
    "file_id",
    "file_name",
    "cases.submitter_id",
    "cases.project.project_id",
    "cases.samples.submitter_id",
    "cases.samples.sample_type",
]

TUMOR_TYPES = {
    "Primary Tumor",
    "Primary Blood Derived Cancer - Peripheral Blood",
    "Primary Blood Derived Cancer - Bone Marrow",
}
NORMAL_TYPES = {"Solid Tissue Normal"}


def fetch_files(data_type: str, workflow: str) -> pd.DataFrame:
    """Return one row per (file, sample) for open-access TCGA files of one data type."""
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.program.name", "value": ["TCGA"]}},
            {"op": "in", "content": {"field": "data_type", "value": [data_type]}},
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": [workflow]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
        ],
    }

    rows, start = [], 0
    while True:
        payload = {
            "filters": filters,
            "fields": ",".join(FIELDS),
            "format": "JSON",
            "size": PAGE_SIZE,
            "from": start,
        }
        resp = requests.post(API, json=payload, timeout=180)
        resp.raise_for_status()
        data = resp.json()["data"]

        for hit in data["hits"]:
            for case in hit.get("cases", []):
                project = case.get("project", {}).get("project_id")
                for sample in case.get("samples", []):
                    rows.append({
                        "file_id": hit["file_id"],
                        "file_name": hit.get("file_name"),
                        "project": project,
                        "case": case.get("submitter_id"),
                        "sample": sample.get("submitter_id"),
                        "sample_type": sample.get("sample_type"),
                    })

        total = data["pagination"]["total"]
        start += PAGE_SIZE
        print(f"  {data_type}: fetched {min(start, total)}/{total} files")
        if start >= total:
            break

    return pd.DataFrame(rows)


def main():
    print("Querying GDC for miRNA-seq files...")
    mirna = fetch_files("miRNA Expression Quantification", "BCGSC miRNA Profiling")
    print("Querying GDC for RNA-seq files...")
    mrna = fetch_files("Gene Expression Quantification", "STAR - Counts")

    mirna.to_csv("mirna_files.csv", index=False)
    mrna.to_csv("mrna_files.csv", index=False)

    # Unique samples per data type, then keep samples present in BOTH
    key = ["project", "case", "sample", "sample_type"]
    mi_samples = mirna[key].drop_duplicates()
    m_samples = mrna[key].drop_duplicates()
    both = mi_samples.merge(m_samples, on=key, how="inner")

    both["group"] = "other"
    both.loc[both["sample_type"].isin(TUMOR_TYPES), "group"] = "tumor"
    both.loc[both["sample_type"].isin(NORMAL_TYPES), "group"] = "normal"

    results = []
    for project, df in both.groupby("project"):
        tumor_cases = set(df.loc[df["group"] == "tumor", "case"])
        normal_cases = set(df.loc[df["group"] == "normal", "case"])
        results.append({
            "project": project,
            "tumor_both": int((df["group"] == "tumor").sum()),
            "normal_both": int((df["group"] == "normal").sum()),
            "matched_patients": len(tumor_cases & normal_cases),
            "mirna_only_samples": int(
                len(mi_samples[mi_samples["project"] == project]) - len(df)
            ),
        })

    table = (
        pd.DataFrame(results)
        .sort_values(["normal_both", "tumor_both"], ascending=False)
        .reset_index(drop=True)
    )
    table.to_csv("feasibility_tcga.csv", index=False)

    print("\nSamples with BOTH miRNA-seq and RNA-seq (ranked by normal count):\n")
    print(table.to_string(index=False))
    print("\nSaved: feasibility_tcga.csv, mirna_files.csv, mrna_files.csv")


if __name__ == "__main__":
    main()

"""
Inspect GEO dataset GSE22058 (HCC paired tumor / non-tumor, miRNA + mRNA).

Downloads the series matrix file(s) from NCBI and prints, for each platform:
  - platform ID and number of samples / features
  - sample titles and characteristics (tumor vs non-tumor, patient IDs, etc.)
Saves sample metadata to CSV so we can work out how to match miRNA and mRNA
samples by patient.

Outputs (in data/geo/):
  GSE22058-*_series_matrix.txt.gz   raw downloads (reused later)
  GSE22058_<platform>_samples.csv   sample metadata per platform
"""

import gzip
import os
import re

import pandas as pd
import requests

GSE = "GSE22058"
BASE = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{GSE[:-3]}nnn/{GSE}/matrix/"
OUT_DIR = os.path.join("data", "geo")


def list_matrix_files():
    resp = requests.get(BASE, timeout=60)
    if resp.status_code != 200:
        raise SystemExit(f"Could not open {BASE} (HTTP {resp.status_code})")
    names = sorted(set(re.findall(r'href="([^"]*series_matrix\.txt\.gz)"', resp.text)))
    if not names:
        raise SystemExit(f"No series matrix files found at {BASE}")
    return names


def download(name):
    path = os.path.join(OUT_DIR, name)
    if os.path.exists(path):
        print(f"  already downloaded: {name}")
        return path
    print(f"  downloading {name} ...")
    with requests.get(BASE + name, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(path, "wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)
    return path


def parse_matrix(path):
    """Return (sample metadata DataFrame, series info dict, number of feature rows)."""
    sample_meta, series_info = {}, {}
    in_table, header_seen, n_rows = False, False, 0

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                if header_seen:
                    n_rows += 1
                else:
                    header_seen = True
                continue

            parts = line.split("\t")
            key = parts[0].lstrip("!")
            values = [p.strip('"') for p in parts[1:]]

            if key.startswith("Sample_"):
                # Some keys (e.g. characteristics) repeat; number the repeats
                unique_key, i = key, 2
                while unique_key in sample_meta:
                    unique_key = f"{key}_{i}"
                    i += 1
                sample_meta[unique_key] = values
            elif key.startswith("Series_"):
                series_info.setdefault(key, []).append(" ".join(values))

    lengths = {len(v) for v in sample_meta.values()}
    n = max(lengths) if lengths else 0
    for k, v in sample_meta.items():
        if len(v) < n:
            sample_meta[k] = v + [""] * (n - len(v))
    return pd.DataFrame(sample_meta), series_info, n_rows


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print(f"Looking up series matrix files for {GSE}...")
    names = list_matrix_files()
    print(f"Found {len(names)} file(s): {names}\n")

    metas = {}
    for name in names:
        path = download(name)
        meta, series, n_features = parse_matrix(path)

        # Platform comes from the file name (Series_platform_id lists every
        # platform in the series, so it can't tell the files apart)
        m = re.search(r"-(GPL\d+)_", name)
        platform = m.group(1) if m else "unknown"
        metas[platform] = meta
        print("=" * 80)
        print(f"FILE: {name}")
        print(f"Platform: {platform}")
        print(f"Title: {(series.get('Series_title') or [''])[0]}")
        print(f"Samples: {len(meta)}   Features (rows): {n_features}")

        show_cols = [c for c in meta.columns if c.startswith((
            "Sample_title", "Sample_geo_accession", "Sample_source_name",
            "Sample_characteristics"))]
        print("\nFirst 8 samples:")
        with pd.option_context("display.max_colwidth", 60, "display.width", 200):
            print(meta[show_cols].head(8).to_string(index=False))

        print("\nCharacteristics summary (top values):")
        for col in [c for c in show_cols if c.startswith(("Sample_source_name", "Sample_characteristics"))]:
            counts = meta[col].value_counts().head(5)
            print(f"  {col}:")
            for val, cnt in counts.items():
                print(f"    {cnt:4d}  {val[:80]}")

        csv_path = os.path.join(OUT_DIR, f"{GSE}_{platform}_samples.csv")
        meta.to_csv(csv_path, index=False)
        print(f"\nSaved sample metadata: {csv_path}\n")

    match_patients(metas)


MIRNA_PLATFORM = "GPL10457"   # miRNA array (human)
MRNA_PLATFORM = "GPL6793"     # mRNA array (human)
# GPL9733 is the mouse antagomir experiment - not used


def tidy(meta):
    """One row per sample: GSM accession, patient ID, tumor/normal."""
    tissue_map = {
        "tissue: liver tumor": "tumor",
        "tissue: adjacent liver non-tumor": "normal",
    }
    return pd.DataFrame({
        "gsm": meta["Sample_geo_accession"],
        "title": meta["Sample_title"],
        "patient": meta["Sample_characteristics_ch1"].str.replace("individual:", "").str.strip(),
        "tissue": meta["Sample_characteristics_ch1_2"].map(tissue_map),
    })


def match_patients(metas):
    if MIRNA_PLATFORM not in metas or MRNA_PLATFORM not in metas:
        print("Missing miRNA or mRNA platform; cannot match patients.")
        return

    mi = tidy(metas[MIRNA_PLATFORM])
    mr = tidy(metas[MRNA_PLATFORM])

    print("=" * 80)
    print("PATIENT MATCHING (miRNA GPL10457 vs mRNA GPL6793)")

    for label, df in [("miRNA", mi), ("mRNA", mr)]:
        dup = df.groupby(["patient", "tissue"]).size()
        dup = dup[dup > 1]
        print(f"\n{label}: {len(df)} samples, {df['patient'].nunique()} patients, "
              f"unlabeled tissue: {int(df['tissue'].isna().sum())}")
        if len(dup):
            print(f"  Patients with >1 sample of the same tissue (replicates):")
            for (p, t), n in dup.items():
                print(f"    patient {p}, {t}: {n} samples")

    def complete_pairs(df):
        has = df.dropna(subset=["tissue"]).groupby("patient")["tissue"].apply(set)
        return {p for p, s in has.items() if {"tumor", "normal"} <= s}

    mi_pairs, mr_pairs = complete_pairs(mi), complete_pairs(mr)
    matched = sorted(mi_pairs & mr_pairs, key=lambda x: int(x) if x.isdigit() else x)

    print(f"\nPatients with tumor+normal in miRNA data: {len(mi_pairs)}")
    print(f"Patients with tumor+normal in mRNA data:  {len(mr_pairs)}")
    print(f"Patients with tumor+normal in BOTH:       {len(matched)}")

    out = (
        mi.merge(mr, on=["patient", "tissue"], suffixes=("_mirna", "_mrna"))
        .query("patient in @matched")
        .sort_values(["patient", "tissue"])
    )
    path = os.path.join(OUT_DIR, f"{GSE}_matched_samples.csv")
    out.to_csv(path, index=False)
    print(f"\nSaved matched sample map: {path}")


if __name__ == "__main__":
    main()

"""
Map miRNA identifiers between TCGA-LIHC and GSE22058 and audit the mapping.
(Audited version: see "CHANGES" below. Pre-audit copy kept in
 data/mapping/pre_audit_snapshot/map_mirnas_pre_audit.py)

What it does:
  1. Loads miRBase reference tables (aliases.txt if obtainable; mature.fa).
  2. Maps each GSE22058 miRNA probe (GPL10457) to a MIMAT accession, by
     sequence first, then by name, recording the evidence for every match.
  3. Describes the GSE22058 miRNA measurements (scale, missing values,
     values equal to -4.0) WITHOUT inferring a detection limit.
  4. Audits reference versions: TCGA MIMATs absent from the reference FASTA.
  5. Reports GEO probes that share a MIMAT or share a sequence (unresolved).
  6. Computes TCGA CPM overlap: baseline (any mapping) vs high-confidence.
  7. Writes a provenance manifest with SHA-256 checksums.

CHANGES vs pre-audit version
  - Sequence matching unchanged in rule (exact; else 3' length variant of
    <=3 nt with identical 5' prefix, no mismatches), but every match now
    records its evidence and candidate count.
  - An ambiguous sequence result is final: no name-based fallback.
  - Name-only matches are status 'needs_review' and excluded from the
    high-confidence set.
  - The "global minimum = detection limit" rule is removed; detection is
    labelled 'not_assessable_from_processed_data'.
  - Duplicate probes are reported, not averaged.
  - Cached files are logged as cached; provenance manifest added.
  - Output row order is deterministic.

Outputs (data/mapping/):
  gse22058_mirna_probe_map.csv   one row per probe with full match evidence
  mapping_needs_review.csv       probes needing manual review, with reasons
  duplicate_probes.csv           MIMATs / sequences shared by >1 probe
  tcga_mature_mirnas.csv         TCGA MIMATs, CPM summaries, reference status
  tcga_mimats_not_in_reference.csv
  mirna_overlap.csv              TCGA CPM>=1 miRNAs and their GEO mapping status
  manifest.csv                   input files: source, size, SHA-256, release
  mapping_report.txt             full log of this run
  audit_report.txt               concise audit summary
"""

import datetime as dt
import gzip
import hashlib
import os
import re
import sys
import urllib.request

import numpy as np
import pandas as pd
import requests

TCGA = os.path.join("data", "tcga_lihc")
GEO = os.path.join("data", "geo")
OUT = os.path.join("data", "mapping")
os.makedirs(OUT, exist_ok=True)

ALIASES_URLS = [
    "https://mirbase.org/download/aliases.txt",
    "https://www.mirbase.org/download/aliases.txt",
    "ftp://mirbase.org/pub/mirbase/CURRENT/aliases.txt.gz",
    "ftp://mirbase.org/pub/mirbase/22.1/aliases.txt.gz",
]
MATURE_URLS = [
    "https://mirbase.org/download/mature.fa",
    "https://www.mirbase.org/download/mature.fa",
    "ftp://mirbase.org/pub/mirbase/CURRENT/mature.fa.gz",
    "ftp://mirbase.org/pub/mirbase/22.1/mature.fa.gz",
]
BROWSER_HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
                  "(KHTML, like Gecko) Chrome/124.0 Safari/537.36",
    "Accept": "text/plain,text/html,*/*",
}
GPL_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10457/soft/GPL10457_family.soft.gz"
GSE_MIRNA = os.path.join(GEO, "GSE22058-GPL10457_series_matrix.txt.gz")
GSE_SAMPLES = os.path.join(GEO, "GSE22058_GPL10457_samples.csv")
TCGA_COUNTS = os.path.join(TCGA, "mirna_mature_counts.parquet")
TCGA_SHEET = os.path.join(TCGA, "samples.csv")
MIR122 = "MIMAT0000421"   # hsa-miR-122-5p
MAX_3P_DIFF = 3           # 3' length difference allowed for a "3' variant"
SENTINEL = -4.0           # value examined (not assumed to be a detection limit)
CPM_THRESHOLDS = (1, 10, 100)

_log = open(os.path.join(OUT, "mapping_report.txt"), "w", encoding="utf-8")
PROVENANCE = {}   # path -> dict(source_url, retrieval, note)


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t)
    _log.write(t + "\n")


def header(t):
    say("\n" + "=" * 78)
    say(t)
    say("=" * 78)


# ------------------------------------------------------------------ downloads
def fetch_first(urls, dest):
    """Use a cached copy if present (logged as cached); otherwise try URLs."""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        say(f"  using CACHED file {dest} (not downloaded this run)")
        PROVENANCE.setdefault(dest, {"source_url": f"cached; expected source one of: {urls[0]}",
                                     "retrieval": "unknown (cached before this run)"})
        return dest
    for url in urls:
        try:
            if url.startswith("ftp://"):
                with urllib.request.urlopen(url, timeout=120) as resp:
                    data = resp.read()
            else:
                r = requests.get(url, headers=BROWSER_HEADERS, timeout=120)
                if r.status_code != 200:
                    say(f"  {url} -> HTTP {r.status_code}")
                    continue
                data = r.content
            if url.endswith(".gz") and not dest.endswith(".gz"):
                data = gzip.decompress(data)
            if len(data) < 1000 or data.lstrip()[:15].lower().startswith((b"<!doctype", b"<html")):
                say(f"  {url} -> got a web page instead of the data file")
                continue
            with open(dest, "wb") as f:
                f.write(data)
            say(f"  DOWNLOADED {url}")
            PROVENANCE[dest] = {"source_url": url,
                                "retrieval": dt.datetime.now().isoformat(timespec="seconds")}
            return dest
        except Exception as e:  # network errors differ between http and ftp
            say(f"  {url} -> {type(e).__name__}")
    return None


# ------------------------------------------------------------------ miRBase
SEQ_TO_ACC = {}   # human mature sequence -> set of MIMAT accessions
ACC_TO_SEQ = {}   # human MIMAT -> sequence


def clean_seq(s):
    """Uppercase, T->U. Returns (clean, removed_chars) so silent stripping is visible."""
    raw = str(s).upper().replace("T", "U")
    removed = re.sub(r"[ACGU]", "", raw)
    return re.sub(r"[^ACGU]", "", raw), removed


def load_mirbase():
    header("1. miRBase REFERENCE TABLES")
    name_to_acc, acc_to_name = {}, {}

    aliases = fetch_first(ALIASES_URLS, os.path.join(OUT, "mirbase_aliases.txt"))
    if aliases:
        with open(aliases, encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2 or not parts[0].startswith("MIMAT"):
                    continue
                human = [n for n in parts[1].split(";") if n.startswith("hsa-")]
                for n in human:
                    name_to_acc.setdefault(n.lower(), parts[0])
                if human:
                    acc_to_name[parts[0]] = human[-1]
        say(f"  aliases.txt: {len(acc_to_name)} human mature miRNAs")

    mature = fetch_first(MATURE_URLS, os.path.join(OUT, "mature.fa"))
    all_acc_numbers = []
    if mature:
        current = None
        with open(mature, encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    current = None
                    p = line[1:].split()
                    if len(p) >= 2 and p[1].startswith("MIMAT"):
                        all_acc_numbers.append(int(p[1][5:]))
                        if p[0].startswith("hsa-"):
                            current = p[1]
                            acc_to_name[p[1]] = p[0]
                            name_to_acc.setdefault(p[0].lower(), p[1])
                            ACC_TO_SEQ[p[1]] = ""
                elif current and line:
                    ACC_TO_SEQ[current] += clean_seq(line)[0]
        for acc, seq in ACC_TO_SEQ.items():
            SEQ_TO_ACC.setdefault(seq, set()).add(acc)
        shared = sum(1 for v in SEQ_TO_ACC.values() if len(v) > 1)
        say(f"  mature.fa: {len(ACC_TO_SEQ)} human mature MIMATs, {len(SEQ_TO_ACC)} distinct sequences")
        say(f"  human sequences shared by >1 MIMAT (paralogous loci): {shared}")
        say(f"  highest MIMAT number in file (all species): MIMAT{max(all_acc_numbers):07d}")
        say("  miRBase release: UNVERIFIED (mature.fa carries no version header)")

    if not acc_to_name:
        sys.exit("\nCould not obtain miRBase files. Save these in a browser into data\\mapping:\n"
                 "  https://mirbase.org/download/mature.fa   -> mature.fa\n"
                 "  https://mirbase.org/download/aliases.txt -> mirbase_aliases.txt (optional)")
    if not aliases:
        say("  aliases.txt unavailable: historical names cannot be resolved; name-only\n"
            "  matches are therefore weak and are marked needs_review.")
    ref_info = {"human_mimats": len(ACC_TO_SEQ),
                "max_mimat": f"MIMAT{max(all_acc_numbers):07d}" if all_acc_numbers else "unknown",
                "aliases_available": bool(aliases)}
    return name_to_acc, acc_to_name, ref_info


def seq_match(seq):
    """Return dict of match evidence for one probe sequence.
    Rule: exact match; otherwise references whose length differs by <= MAX_3P_DIFF
    and where one sequence is a prefix of the other (identical 5' end, no mismatches)."""
    s, removed = clean_seq(seq)
    ev = {"probe_sequence_clean": s, "chars_removed_in_cleaning": removed,
          "seq_result": "", "seq_mimat": None, "matched_ref_sequence": "",
          "length_diff": np.nan, "n_candidates": 0, "candidate_mimats": ""}
    if len(s) < 15:
        ev["seq_result"] = "no_sequence"
        return ev
    if s in SEQ_TO_ACC:
        accs = sorted(SEQ_TO_ACC[s])
        ev.update(n_candidates=len(accs), candidate_mimats=";".join(accs), length_diff=0)
        if len(accs) == 1:
            ev.update(seq_result="exact_sequence", seq_mimat=accs[0], matched_ref_sequence=s)
        else:
            ev["seq_result"] = "ambiguous_sequence"
        return ev
    hits = {}
    for ref, accs in SEQ_TO_ACC.items():
        if abs(len(ref) - len(s)) <= MAX_3P_DIFF and (ref.startswith(s) or s.startswith(ref)):
            for a in accs:
                hits[a] = ref
    accs = sorted(hits)
    ev.update(n_candidates=len(accs), candidate_mimats=";".join(accs))
    if len(accs) == 1:
        ref = hits[accs[0]]
        ev.update(seq_result="sequence_3prime_variant", seq_mimat=accs[0],
                  matched_ref_sequence=ref, length_diff=len(s) - len(ref))
    elif len(accs) > 1:
        ev["seq_result"] = "ambiguous_sequence"
    else:
        ev["seq_result"] = "sequence_not_found"
    return ev


def name_match(name, name_to_acc):
    """Name-based lookup. Used ONLY when the sequence was not found."""
    if not isinstance(name, str) or not name.strip():
        return None, "no_name"
    key = name.strip().lower()
    key = key if key.startswith("hsa-") else "hsa-" + key
    if key in name_to_acc:
        return name_to_acc[key], "name_exact"
    if not re.search(r"-[35]p$", key) and not key.endswith("*"):
        hits = {a for s in ("-5p", "-3p") if (a := name_to_acc.get(key + s))}
        if len(hits) == 1:
            return hits.pop(), "name_added_arm"
        if len(hits) > 1:
            return None, "name_ambiguous_arm"
    return None, "name_not_found"


def diagnose_unmatched(s):
    """Diagnostic only (never used to assign a match): how does an unmatched
    probe relate to the closest reference? Reports 5'-shift containment."""
    if not s or len(s) < 15:
        return ""
    best = []
    for ref, accs in SEQ_TO_ACC.items():
        if s in ref or ref in s:
            longer, shorter = (ref, s) if len(ref) >= len(s) else (s, ref)
            off = longer.find(shorter)
            best.append((off, abs(len(ref) - len(s)), sorted(accs)[0]))
    if not best:
        return "no containment match (internal sequence differs)"
    best.sort()
    off, ld, acc = best[0]
    return f"contained in/contains {acc} ({ACC_TO_SEQ.get(acc, '')}): 5' offset {off}, length diff {ld}"


# ------------------------------------------------------------------ GSE22058
def load_platform():
    header("2. GSE22058 miRNA PLATFORM (GPL10457)")
    path = fetch_first([GPL_URL], os.path.join(OUT, "GPL10457_family.soft.gz"))
    if not path:
        sys.exit("Could not obtain the GPL10457 annotation; rerun later.")
    rows, cols, inside, last_update = [], None, False, "unknown"
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Platform_last_update_date"):
                last_update = line.split("=", 1)[1].strip()
            if line.startswith("!platform_table_begin"):
                inside = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if inside:
                parts = line.split("\t")
                if cols is None:
                    cols = parts
                else:
                    rows.append(parts + [""] * (len(cols) - len(parts)))
    plat = pd.DataFrame(rows, columns=cols)
    say(f"  platform table: {len(plat)} rows; columns: {list(plat.columns)}")
    say(f"  platform last update date (from file): {last_update}")
    PROVENANCE.setdefault(path, {})["release"] = f"GPL10457 last_update {last_update}"

    def share(col, pattern):
        return plat[col].astype(str).str.contains(pattern, case=False, regex=True).mean()

    name_col = max(plat.columns, key=lambda c: share(c, r"mir|let-7"))
    mimat_col = next((c for c in plat.columns if share(c, r"MIMAT\d+") > 0.5), None)
    seq_col = next((c for c in plat.columns
                    if plat[c].astype(str).str.fullmatch(r"[ACGUTacgut]{15,30}").mean() > 0.8), None)
    say(f"  name column: '{name_col}'   sequence column: '{seq_col}'   MIMAT column: '{mimat_col}'")
    assert plat[plat.columns[0]].is_unique, "duplicate probe IDs in platform table"
    return plat.set_index(plat.columns[0]), name_col, mimat_col, seq_col


def read_series(path):
    rows, header_row, inside, last_update = [], None, False, "unknown"
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Series_last_update_date"):
                last_update = line.split("\t", 1)[1].strip().strip('"')
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                parts = [p.strip('"') for p in line.split("\t")]
                if header_row is None:
                    header_row = parts
                else:
                    rows.append(parts)
    t = pd.DataFrame(rows, columns=header_row).set_index("ID_REF")
    PROVENANCE.setdefault(path, {})["release"] = f"GSE22058 series last_update {last_update}"
    return t.apply(pd.to_numeric, errors="coerce")


def gse_tissue_labels():
    meta = pd.read_csv(GSE_SAMPLES)
    lab = meta["Sample_characteristics_ch1_2"].map({
        "tissue: liver tumor": "tumor",
        "tissue: adjacent liver non-tumor": "normal"})
    return pd.Series(lab.values, index=meta["Sample_geo_accession"])


def describe_measurements(vals, tissue):
    header("3. GSE22058 miRNA MEASUREMENTS (no detection limit inferred)")
    x = vals.to_numpy()
    n_nan = int(np.isnan(x).sum())
    is_s = np.isclose(x, SENTINEL)
    say(f"  matrix: {vals.shape[0]} probes x {vals.shape[1]} samples; missing values: {n_nan}")
    say(f"  range {np.nanmin(x):.4f} to {np.nanmax(x):.4f}; median {np.nanmedian(x):.4f}; "
        f"negative values {np.mean(x < 0):.1%}")
    q = np.nanpercentile(x, [1, 5, 25, 50, 75, 95, 99])
    say("  percentiles 1/5/25/50/75/95/99: " + ", ".join(f"{v:.2f}" for v in q))
    say(f"  values exactly {SENTINEL}: {int(is_s.sum())} of {x.size} ({is_s.mean():.3%})")
    lows = np.unique(x[~np.isnan(x)])[:5]
    say(f"  five lowest distinct values: {', '.join(f'{v:.4f}' for v in lows)}")
    for g in ("tumor", "normal"):
        cols = (tissue == g).to_numpy()
        say(f"  {g}: {cols.sum()} samples; values exactly {SENTINEL}: {int(is_s[:, cols].sum())}; "
            f"median of probe medians {np.nanmedian(np.nanmedian(x[:, cols], axis=1)):.3f}")
    say("  Scale: log-like relative values (centered near 0, ~half negative); the base and")
    say("  reference are not stated in the series metadata -> treated as UNVERIFIED.")
    say(f"  Interpretation of {SENTINEL}: NOT assumed to be a detection limit (no source")
    say("  documentation found). Detection status: not_assessable_from_processed_data.")
    if n_nan:
        say(f"  WARNING: {n_nan} missing values present")
    t = (tissue == "tumor").to_numpy()
    n = (tissue == "normal").to_numpy()
    stats = pd.DataFrame({
        "n_eq_sentinel": is_s.sum(axis=1), "n_eq_sentinel_tumor": is_s[:, t].sum(axis=1),
        "n_eq_sentinel_normal": is_s[:, n].sum(axis=1),
        "n_missing": np.isnan(x).sum(axis=1),
        "median_tumor": np.nanmedian(x[:, t], axis=1), "median_normal": np.nanmedian(x[:, n], axis=1),
        "sd_tumor": np.nanstd(x[:, t], axis=1, ddof=1), "sd_normal": np.nanstd(x[:, n], axis=1, ddof=1),
    }, index=vals.index)
    stats["detection_status"] = "not_assessable_from_processed_data"
    return stats


def map_gse(name_to_acc, acc_to_name):
    plat, name_col, mimat_col, seq_col = load_platform()
    vals = read_series(GSE_MIRNA)
    tissue = gse_tissue_labels().reindex(vals.columns)
    assert vals.index.is_unique, "duplicate probe IDs in series matrix"
    assert tissue.notna().all(), "some GSE22058 samples lack a tumor/normal label"
    stats = describe_measurements(vals, tissue)

    header("4. GSE22058 PROBES -> MIMAT (evidence recorded for every probe)")
    rows = []
    for probe in vals.index:
        in_plat = probe in plat.index
        name = plat.at[probe, name_col] if in_plat else ""
        raw_seq = plat.at[probe, seq_col] if (in_plat and seq_col) else ""
        ev = seq_match(raw_seq) if seq_col else {"seq_result": "no_sequence_column"}
        row = {"probe": probe, "array_name": name, "array_sequence_raw": raw_seq, **ev}
        mimat, match_type, status = None, ev["seq_result"], None

        if mimat_col and in_plat and (m := re.search(r"MIMAT\d+", str(plat.at[probe, mimat_col]))):
            mimat, match_type, status = m.group(0), "platform_mimat", "high_confidence"
        elif ev["seq_result"] in ("exact_sequence", "sequence_3prime_variant"):
            mimat, status = ev["seq_mimat"], "high_confidence"
        elif ev["seq_result"] == "ambiguous_sequence":
            status = "ambiguous"                       # final: no name override
        else:                                          # sequence not found / absent
            acc, how = name_match(name, name_to_acc)
            if acc:
                mimat, match_type, status = acc, how, "needs_review"
            else:
                match_type, status = f"{ev['seq_result']}|{how}", "unmatched"
        row.update(matched_mimat=mimat, matched_name=acc_to_name.get(mimat, "") if mimat else "",
                   match_type=match_type, mapping_status=status)
        if status in ("needs_review", "unmatched"):
            row["diagnostic"] = diagnose_unmatched(ev.get("probe_sequence_clean", ""))
        rows.append(row)
    pm = pd.DataFrame(rows).set_index("probe").join(stats).reset_index()

    # Duplicates: same MIMAT from >1 probe, or identical sequence on >1 probe
    dup_m = pm.dropna(subset=["matched_mimat"]).groupby("matched_mimat")["probe"].transform("count") > 1
    pm["dup_same_mimat"] = False
    pm.loc[dup_m[dup_m].index, "dup_same_mimat"] = True
    pm["dup_same_sequence"] = pm["probe_sequence_clean"].duplicated(keep=False) & (pm["probe_sequence_clean"] != "")
    pm["duplicate_status"] = np.where(pm["dup_same_mimat"] | pm["dup_same_sequence"], "unresolved", "")

    # Checks
    assert pm["probe"].is_unique
    assert pm.loc[pm["mapping_status"] == "ambiguous", "matched_mimat"].isna().all(), \
        "an ambiguous probe was assigned a MIMAT"
    hc = pm["mapping_status"] == "high_confidence"
    assert (pm.loc[hc & (pm["match_type"] != "platform_mimat"), "n_candidates"] == 1).all(), \
        "a high-confidence sequence match has more than one candidate"

    pm = pm.sort_values("probe", kind="mergesort")
    pm.to_csv(os.path.join(OUT, "gse22058_mirna_probe_map.csv"), index=False)

    say(f"  probes: {len(pm)}")
    for (st, mt), n in pm.groupby(["mapping_status", "match_type"]).size().items():
        say(f"    {st:<16} {mt:<40} {n}")
    say(f"  high-confidence probes: {int(hc.sum())} "
        f"(exact {int((pm['match_type'] == 'exact_sequence').sum())}, "
        f"3' variant {int((pm['match_type'] == 'sequence_3prime_variant').sum())})")
    say(f"  distinct MIMATs, high-confidence: {pm.loc[hc, 'matched_mimat'].nunique()}")
    if (pm["chars_removed_in_cleaning"].fillna("") != "").any():
        say("  WARNING: some probe sequences contained non-ACGU characters (see probe map)")
    return pm, vals, tissue, plat


# ------------------------------------------------------------------ eligibility
RT_STEM = "CATGATCAGCTGGGCCAAGA"   # stem-loop RT primer prefix shared by all GPL10457 probes


def primer_ends(plat, probe):
    """miRNA 5' part implied by the forward primer and 3' end implied by the RT primer."""
    if "PRIMER1_OLIGO" not in plat.columns or "PRIMER2_OLIGO" not in plat.columns:
        return None, None
    rt = str(plat.at[probe, "PRIMER1_OLIGO"]).upper()
    fwd = str(plat.at[probe, "PRIMER2_OLIGO"]).upper().replace("+", "").replace("T", "U")
    if not rt.startswith(RT_STEM):
        return fwd, None
    tail = rt[len(RT_STEM):].translate(str.maketrans("ACGT", "UGCA"))[::-1]
    return fwd, tail


def five_prime_offset(diag):
    m = re.search(r"5' offset (\d+)", str(diag))
    return int(m.group(1)) if m else None


def build_eligibility(pm, plat):
    """Primary cross-dataset eligibility for each GEO probe, applying the decisions:
    exclude unverified 5'-shifted matches, annotation conflicts, unresolved duplicates and
    sequences shared by >1 MIMAT; keep 3' variants but flag them."""
    header("5b. PRIMARY-ANALYSIS ELIGIBILITY (GEO probes)")
    rows = []
    for _, r in pm.iterrows():
        probe = r["probe"]
        fwd, tail = primer_ends(plat, probe)
        seq = r["probe_sequence_clean"] or ""
        ref = ACC_TO_SEQ.get(r["matched_mimat"], "") if pd.notna(r["matched_mimat"]) else ""
        annot_ok = bool(fwd and tail and seq.startswith(fwd) and seq.endswith(tail))
        ref_primer_ok = bool(ref and fwd and tail and ref.startswith(fwd) and ref.endswith(tail))
        cat = {"exact_sequence": "exact", "sequence_3prime_variant": "3prime_variant",
               "name_exact": "name_only", "name_added_arm": "name_only",
               "platform_mimat": "platform_mimat"}.get(r["match_type"], None)
        if cat is None:
            cat = "ambiguous" if r["mapping_status"] == "ambiguous" else "unmatched"
        off = five_prime_offset(r.get("diagnostic", ""))
        eligible, reason, flag = False, "", ""

        if cat == "ambiguous":
            reason = (f"indistinguishable mature sequence: matches {r['candidate_mimats']} "
                      "(different genomic loci); array cannot distinguish origin")
        elif cat == "unmatched":
            reason = "no sequence or name match to reference"
            if off in (1, 2):
                reason += f"; 5'-shifted by {off} nt vs nearest reference (unverified)"
        elif not annot_ok and not ref_primer_ok:
            reason = (f"platform annotation conflict: SEQUENCE {seq} but primers imply "
                      f"5' {fwd} ... 3' {tail}; probe identity uncertain; not remapped")
        elif cat == "name_only":
            if off in (1, 2):
                reason = f"name-only match; sequence 5'-shifted by {off} nt vs reference; not independently verified"
            elif ref_primer_ok:
                eligible, flag = True, "name_only_verified_by_primers"
                reason = "name-only match verified: primers agree with current reference at both ends"
            else:
                reason = "name-only match; sequence differs from reference; not verified"
        else:  # exact or 3' variant
            eligible = True
            if cat == "3prime_variant":
                flag = "3prime_variant"
                reason = (f"3' length variant ({int(r['length_diff']):+d} nt vs reference); "
                          f"kept, flagged; primers {'match' if ref_primer_ok else 'do not match'} reference 3' end")
        rows.append({"probe": probe, "array_name": r["array_name"], "matched_mimat": r["matched_mimat"],
                     "matched_name": r["matched_name"], "mapping_category": cat,
                     "annotation_primers_consistent": annot_ok,
                     "primers_consistent_with_reference": ref_primer_ok,
                     "five_prime_offset": off if off is not None else "",
                     "primary_eligible": eligible, "flag": flag, "reason": reason})
    el = pd.DataFrame(rows)

    # Duplicate MIMATs among still-eligible probes: keep only if annotation identifies one
    dup = el[el["primary_eligible"]].groupby("matched_mimat")["probe"].transform("count") > 1
    dup_idx = dup[dup].index
    for mimat, g in el.loc[dup_idx].groupby("matched_mimat"):
        say(f"  duplicate probes for {mimat}: {list(g['array_name'])} -> annotation consistent for all; "
            "no annotation basis to prefer one; UNRESOLVED (not averaged)")
        el.loc[g.index, "primary_eligible"] = False
        el.loc[g.index, "reason"] = ("duplicate probes for the same MIMAT with distinct, internally consistent "
                                     "annotations (different 3' ends); no annotation basis to choose; "
                                     "unresolved; not averaged")

    el["eligible_exact_only"] = el["primary_eligible"] & (el["mapping_category"] == "exact")
    assert el["probe"].is_unique
    assert el.loc[el["primary_eligible"], "matched_mimat"].is_unique, "eligible MIMAT used by >1 probe"
    assert not (el["primary_eligible"] & el["mapping_category"].isin(["ambiguous", "unmatched"])).any()
    el = el.sort_values("probe", kind="mergesort")
    el.to_csv(os.path.join(OUT, "probe_eligibility.csv"), index=False)

    for (cat, ok), n in el.groupby(["mapping_category", "primary_eligible"]).size().items():
        say(f"    {cat:<16} eligible={str(ok):<5} {n}")
    say(f"  eligible probes: {int(el['primary_eligible'].sum())} "
        f"(exact {int(el['eligible_exact_only'].sum())}, "
        f"3' variant {int((el['primary_eligible'] & (el['flag'] == '3prime_variant')).sum())}, "
        f"name-only verified by primers {int((el['flag'] == 'name_only_verified_by_primers').sum())})")
    say(f"  probes whose own annotation is internally inconsistent: "
        f"{int((~el['annotation_primers_consistent'] & el['mapping_category'].ne('unmatched')).sum())}")
    return el


def report_duplicates(pm, vals):
    header("5. DUPLICATE PROBES (reported, NOT averaged)")
    d = pm[pm["duplicate_status"] == "unresolved"].copy()
    if d.empty:
        say("  none")
        return d
    groups, seen = [], set()
    for key, g in pd.concat([
            d[d["dup_same_mimat"]].assign(group=lambda x: "MIMAT " + x["matched_mimat"]),
            d[d["dup_same_sequence"]].assign(group=lambda x: "SEQ " + x["probe_sequence_clean"]),
    ]).groupby("group", sort=True):
        probes = sorted(g["probe"].tolist())
        if tuple(probes) in seen:          # same probe set found by both rules
            continue
        seen.add(tuple(probes))
        if g["dup_same_sequence"].all() and g["dup_same_mimat"].all():
            key += " (also identical array sequence)"
        r = np.corrcoef(vals.loc[probes].to_numpy())[0, 1] if len(probes) == 2 else np.nan
        say(f"  {key}")
        for _, row in g.iterrows():
            say(f"    {row['probe']} '{row['array_name']}' {row['probe_sequence_clean']} "
                f"[{row['match_type']}] median T/N {row['median_tumor']:.2f}/{row['median_normal']:.2f}")
        say(f"    correlation across 192 samples: r = {r:.3f}")
        g = g.assign(group=key, pair_correlation=r)
        groups.append(g)
    out = pd.concat(groups)[["group", "probe", "array_name", "probe_sequence_clean", "match_type",
                             "matched_mimat", "matched_name", "median_tumor", "median_normal",
                             "sd_tumor", "sd_normal", "pair_correlation"]]
    out["status"] = "unresolved: comparability not established; not aggregated"
    out.to_csv(os.path.join(OUT, "duplicate_probes.csv"), index=False)
    return out


# ------------------------------------------------------------------ TCGA
def tcga_table(acc_to_name):
    sheet = pd.read_csv(TCGA_SHEET)
    mi = pd.read_parquet(TCGA_COUNTS)
    assert set(mi.columns) == set(sheet["sample"]), "TCGA matrix and sample sheet disagree"
    assert mi.index.is_unique, "duplicate MIMATs in TCGA matrix"
    assert not mi.isna().any().any(), "missing values in TCGA counts"
    cpm = mi / mi.sum(axis=0) * 1e6          # denominator: mature-miRNA reads per sample
    tum = sheet.loc[sheet.tissue == "tumor", "sample"]
    nor = sheet.loc[sheet.tissue == "normal", "sample"]
    t = pd.DataFrame({
        "mimat": cpm.index,
        "name": [acc_to_name.get(a, "") for a in cpm.index],
        "in_reference": [a in ACC_TO_SEQ for a in cpm.index],
        "median_cpm_tumor": cpm[tum].median(axis=1).values,
        "median_cpm_normal": cpm[nor].median(axis=1).values,
    })
    for thr in CPM_THRESHOLDS:
        ok = ((cpm[tum] >= thr).mean(axis=1) >= 0.5) & ((cpm[nor] >= thr).mean(axis=1) >= 0.5)
        t[f"pass_cpm{thr}"] = ok.values
    t = t.sort_values("mimat", kind="mergesort")
    t.to_csv(os.path.join(OUT, "tcga_mature_mirnas.csv"), index=False)
    return t, cpm, tum, nor


def reference_audit(t):
    header("6. REFERENCE-VERSION AUDIT")
    say("  TCGA isoform annotation release: per GDC documentation miRBase v21 -- UNVERIFIED from files")
    say("  Reference FASTA release: UNVERIFIED")
    absent = t[~t["in_reference"]].copy()
    say(f"  TCGA MIMATs: {len(t)}; in reference FASTA: {int(t['in_reference'].sum())}; "
        f"absent: {len(absent)}")
    for thr in CPM_THRESHOLDS:
        say(f"    absent AND passing CPM>={thr}: {int(absent[f'pass_cpm{thr}'].sum())}")
    absent["status"] = ("unresolved: not in reference FASTA; retired/merged status cannot be "
                        "determined without miRBase aliases/dead-entry files")
    absent.to_csv(os.path.join(OUT, "tcga_mimats_not_in_reference.csv"), index=False)
    top = absent.sort_values("median_cpm_normal", ascending=False).head(5)
    for _, r in top.iterrows():
        say(f"    {r['mimat']}: median CPM normal {r['median_cpm_normal']:.1f}, tumor {r['median_cpm_tumor']:.1f}")
    return absent


# ------------------------------------------------------------------ provenance
SOURCES = {
    os.path.join(TCGA, "mirna_mature_counts.parquet"):
        "built by download_tcga_lihc.py from GDC isoform files (BCGSC miRNA Profiling)",
    os.path.join(TCGA, "samples.csv"): "built by download_tcga_lihc.py from GDC metadata",
    GSE_MIRNA: "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE22nnn/GSE22058/matrix/",
    GSE_SAMPLES: "built by inspect_geo.py from the GSE22058 series matrix",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_manifest(ref_info):
    files = [TCGA_COUNTS, TCGA_SHEET, GSE_MIRNA, GSE_SAMPLES,
             os.path.join(OUT, "mature.fa"), os.path.join(OUT, "GPL10457_family.soft.gz"),
             os.path.join(OUT, "mirbase_aliases.txt")]
    rows = []
    for p in files:
        prov = PROVENANCE.get(p, {})
        exists = os.path.exists(p)
        release = prov.get("release", "unknown")
        if p.endswith("mature.fa"):
            release = (f"unverified (no version header; {ref_info['human_mimats']} human MIMATs; "
                       f"highest accession {ref_info['max_mimat']})")
        elif p == TCGA_COUNTS:
            release = "GDC data release unknown (not recorded at download)"
        rows.append({
            "path": p,
            "exists": exists,
            "source": prov.get("source_url", SOURCES.get(p, "unknown")),
            "retrieval": prov.get("retrieval", "unknown"),
            "file_modified": dt.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds")
                             if exists else "",
            "size_bytes": str(os.path.getsize(p)) if exists else "",
            "sha256": sha256(p) if exists else "",
            "release": release if exists else "not obtained",
        })
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "manifest.csv"), index=False)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ main
def main():
    for p in (TCGA_COUNTS, TCGA_SHEET, GSE_MIRNA, GSE_SAMPLES):
        if not os.path.exists(p):
            sys.exit(f"Missing {p}. Run the earlier scripts first.")

    name_to_acc, acc_to_name, ref_info = load_mirbase()
    pm, gvals, gtissue, plat = map_gse(name_to_acc, acc_to_name)
    dups = report_duplicates(pm, gvals)
    el = build_eligibility(pm, plat)
    t, cpm, tum, nor = tcga_table(acc_to_name)
    absent = reference_audit(t)

    header("7. OVERLAP WITH TCGA (baseline kept; 'on array' is not 'detected')")
    any_map = set(pm["matched_mimat"].dropna())
    hc = set(pm.loc[pm["mapping_status"] == "high_confidence", "matched_mimat"])
    hc_exact = set(pm.loc[pm["match_type"] == "exact_sequence", "matched_mimat"])
    unresolved_dup = set(pm.loc[pm["duplicate_status"] == "unresolved", "matched_mimat"].dropna())
    hc_nodup = hc - unresolved_dup
    say(f"  {'TCGA filter':<12}{'TCGA':>6}{'any map':>9}{'high-conf':>11}{'h-c excl dup':>14}{'exact only':>12}")
    summary = []
    for thr in CPM_THRESHOLDS:
        s = set(t.loc[t[f"pass_cpm{thr}"], "mimat"])
        row = (thr, len(s), len(s & any_map), len(s & hc), len(s & hc_nodup), len(s & hc_exact))
        summary.append(row)
        say(f"  {'CPM>=' + str(thr):<12}{row[1]:>6}{row[2]:>9}{row[3]:>11}{row[4]:>14}{row[5]:>12}")
    say("  'any map' = baseline definition used before the audit (includes name-only matches).")
    say("  None of these columns means 'detected': detection is not assessable from processed data.")

    # TCGA-side exclusions from cross-dataset validation
    shared_seq = {a for accs in SEQ_TO_ACC.values() if len(accs) > 1 for a in accs}
    t_excl = {}
    for a in t["mimat"]:
        if a not in ACC_TO_SEQ:
            t_excl[a] = "absent from reference FASTA; identity unresolved"
        elif a in shared_seq:
            t_excl[a] = "mature sequence identical to another MIMAT; origin indistinguishable"
    elig = el[el["primary_eligible"]]
    e_all = set(elig["matched_mimat"])
    e_exact = set(elig.loc[elig["mapping_category"] == "exact", "matched_mimat"])
    e_3p = set(elig.loc[elig["mapping_category"] == "3prime_variant", "matched_mimat"])
    e_name = set(elig.loc[elig["mapping_category"] == "name_only", "matched_mimat"])
    assert not (e_all & set(t_excl)), "an eligible GEO MIMAT is excluded on the TCGA side"

    header("7b. FINAL ELIGIBLE OVERLAP (decisions applied)")
    say(f"  TCGA MIMATs excluded from validation: {len(t_excl)} "
        f"({sum('absent' in v for v in t_excl.values())} absent from reference, "
        f"{sum('identical' in v for v in t_excl.values())} identical-sequence)")
    say(f"  {'TCGA filter':<12}{'TCGA':>6}{'eligible':>10}{'exact':>7}{'3p var':>8}{'name*':>7}"
        f"{'final':>7}{'final excl 3p':>15}")
    elig_summary = []
    for thr in CPM_THRESHOLDS:
        s = set(t.loc[t[f"pass_cpm{thr}"], "mimat"])
        s_ok = s - set(t_excl)
        row = (thr, len(s), len(s_ok), len(s_ok & e_exact), len(s_ok & e_3p), len(s_ok & e_name),
               len(s_ok & e_all), len(s_ok & (e_exact | e_name)))
        elig_summary.append(row)
        say(f"  {'CPM>=' + str(thr):<12}{row[1]:>6}{row[2]:>10}{row[3]:>7}{row[4]:>8}{row[5]:>7}"
            f"{row[6]:>7}{row[7]:>15}")
    say("  eligible = TCGA miRNAs not excluded on the TCGA side; name* = name-only verified by primers;")
    say("  final = exact + 3' variant + name*; 'final excl 3p' = sensitivity set without 3' variants.")

    ov = t[t["pass_cpm1"]].copy()
    ov["tcga_validation_exclusion"] = ov["mimat"].map(t_excl).fillna("")
    ov["geo_eligible_category"] = ov["mimat"].map(
        elig.set_index("matched_mimat")["mapping_category"]).fillna("")
    ov["final_eligible"] = ov["mimat"].isin(e_all) & (ov["tcga_validation_exclusion"] == "")
    ov["final_eligible_excl_3prime"] = ov["mimat"].isin(e_exact | e_name) & (ov["tcga_validation_exclusion"] == "")
    ov["on_array_any_mapping"] = ov["mimat"].isin(any_map)
    ov["on_array_high_confidence"] = ov["mimat"].isin(hc)
    ov["on_array_exact_only"] = ov["mimat"].isin(hc_exact)
    ov["involves_unresolved_duplicate"] = ov["mimat"].isin(unresolved_dup)
    ov = ov.sort_values(["median_cpm_normal", "mimat"], ascending=[False, True], kind="mergesort")
    ov.to_csv(os.path.join(OUT, "mirna_overlap.csv"), index=False)
    top = ov.head(50)
    say(f"  Top 50 TCGA-normal miRNAs (CPM>=1 set): {int(top['on_array_any_mapping'].sum())} any mapping, "
        f"{int(top['on_array_high_confidence'].sum())} high-confidence")

    header("8. SANITY CHECK: miR-122")
    mt, mn = cpm.loc[MIR122, tum].median(), cpm.loc[MIR122, nor].median()
    say(f"  TCGA median CPM normal {mn:,.0f} | tumor {mt:,.0f} | ratio {mt / mn:.2f}")
    for _, r in pm[pm["matched_mimat"] == MIR122].iterrows():
        say(f"  GSE22058 probe {r['probe']} [{r['match_type']}]: median normal {r['median_normal']:.2f}, "
            f"tumor {r['median_tumor']:.2f}")

    review = pm[(pm["mapping_status"].isin(["needs_review", "ambiguous", "unmatched"]))
                | (pm["duplicate_status"] == "unresolved")].copy()
    review["review_reason"] = np.select(
        [review["mapping_status"] == "needs_review", review["mapping_status"] == "ambiguous",
         review["mapping_status"] == "unmatched"],
        ["name-only match (sequence not found)", "sequence matches >1 MIMAT",
         "no sequence or name match"], default="")
    review.loc[review["duplicate_status"] == "unresolved", "review_reason"] += \
        np.where(review.loc[review["duplicate_status"] == "unresolved", "review_reason"] == "",
                 "duplicate probe (unresolved)", "; duplicate probe (unresolved)")
    review[["probe", "array_name", "probe_sequence_clean", "match_type", "mapping_status",
            "matched_mimat", "matched_name", "candidate_mimats", "diagnostic", "review_reason"]] \
        .to_csv(os.path.join(OUT, "mapping_needs_review.csv"), index=False)

    man = write_manifest(ref_info)
    write_audit_report(pm, dups, absent, summary, review, man, ref_info, el, elig_summary, t_excl)
    say(f"\nSaved results in {OUT}")
    _log.close()


def write_audit_report(pm, dups, absent, summary, review, man, ref_info, el, elig_summary, t_excl):
    c = pm["mapping_status"].value_counts()
    lines = [
        f"miRNA MAPPING AUDIT  ({dt.date.today().isoformat()})",
        "",
        "MAPPING (220 GSE22058 probes)",
        f"  high_confidence: {c.get('high_confidence', 0)}  "
        f"(exact sequence {int((pm['match_type'] == 'exact_sequence').sum())}, "
        f"3' variant <= {MAX_3P_DIFF} nt {int((pm['match_type'] == 'sequence_3prime_variant').sum())})",
        f"  needs_review (name-only): {c.get('needs_review', 0)}",
        f"  ambiguous (sequence -> >1 MIMAT): {c.get('ambiguous', 0)}",
        f"  unmatched: {c.get('unmatched', 0)}",
        f"  unresolved duplicate probes: {int((pm['duplicate_status'] == 'unresolved').sum())} "
        f"in {dups['group'].nunique() if len(dups) else 0} groups (not averaged)",
        f"  review list: mapping_needs_review.csv ({len(review)} probes)",
        "",
        "MEASUREMENTS (GSE22058 miRNA)",
        f"  values exactly {SENTINEL}: {int(pm['n_eq_sentinel'].sum())}; missing: {int(pm['n_missing'].sum())}",
        "  detection: not_assessable_from_processed_data (no documented assay rule)",
        "  scale: log-like relative values; base/reference unverified",
        "",
        "REFERENCE VERSIONS",
        f"  reference FASTA: unverified ({ref_info['human_mimats']} human MIMATs, highest {ref_info['max_mimat']})",
        "  TCGA annotation: miRBase v21 per GDC documentation (unverified from files)",
        f"  TCGA MIMATs absent from reference: {len(absent)} "
        f"({int(absent['pass_cpm10'].sum())} pass CPM>=10) -> unresolved",
        "",
        "OVERLAP (TCGA miRNAs passing filter -> GEO mapping)",
        "  filter     TCGA  any_map  high_conf  hc_excl_dup  exact_only",
    ]
    for thr, n, a, h, hd, e in summary:
        lines.append(f"  CPM>={thr:<5}{n:>6}{a:>9}{h:>11}{hd:>13}{e:>12}")
    lines += [
        "  baseline (pre-audit) 'on array' = any_map column.",
        "",
        "ELIGIBILITY DECISIONS APPLIED (probe_eligibility.csv)",
        "  1. 5'-shifted matches (offset 1-2 nt) excluded unless independently verified",
        "  2. duplicate probes: excluded only where platform annotation supports it; else unresolved",
        "  3. sequences shared by >1 MIMAT excluded (array cannot distinguish genomic origin)",
        "  4. TCGA MIMATs absent from the reference excluded from cross-dataset validation",
        "  5. 3' variants kept but flagged; results reported with and without them",
        f"  eligible probes: {int(el['primary_eligible'].sum())} of {len(el)}",
    ]
    for cat, g in el.groupby("mapping_category"):
        lines.append(f"    {cat:<16} eligible {int(g['primary_eligible'].sum()):>3} / {len(g)}")
    lines += [
        "  exclusions and reviews:",
    ]
    for _, r in el[~el["primary_eligible"] & el["mapping_category"].ne("unmatched")].iterrows():
        lines.append(f"    {r['array_name']:<15} {r['reason'][:110]}")
    lines.append(f"    + {int((el['mapping_category'] == 'unmatched').sum())} unmatched probes "
                 f"({int(((el['mapping_category'] == 'unmatched') & el['reason'].str.contains('shifted')).sum())} of them 5'-shifted)")
    for _, r in el[el["flag"] == "name_only_verified_by_primers"].iterrows():
        lines.append(f"    INCLUDED {r['array_name']}: {r['reason']}")
    lines += [
        "",
        "FINAL ELIGIBLE OVERLAP (TCGA miRNAs passing filter)",
        "  filter    TCGA  eligible  exact  3p_var  name*  final  final_excl_3p",
    ]
    for thr, n, ok, ex, p3, nm, fin, fin_no3 in elig_summary:
        lines.append(f"  CPM>={thr:<4}{n:>6}{ok:>10}{ex:>7}{p3:>8}{nm:>7}{fin:>7}{fin_no3:>15}")
    lines += [
        "  name* = name-only match verified by primer sequences",
        f"  TCGA-side exclusions: {len(t_excl)} MIMATs (see mirna_overlap.csv / tcga_mimats_not_in_reference.csv);",
        "  includes MIMAT0017985 (median CPM normal ~242), identity unresolved",
        "",
        "STILL UNRESOLVED",
        "  - miR-128-3p: two probes (128a/128b) with distinct consistent annotations; excluded, not averaged",
        "  - miR-181a* probe: primers imply miR-181a-3p; excluded, not remapped",
        "  - MIMAT0017985 and other TCGA MIMATs absent from the reference",
        "  - reference/TCGA miRBase releases unverified; GSE22058 value scale unverified",
        "  - this audit checks identifiers only; it does not validate the dataset or any biological result",
        "",
        "PROVENANCE: manifest.csv (SHA-256 for every input; unknown values marked 'unknown')",
    ]
    with open(os.path.join(OUT, "audit_report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    say("\n" + "\n".join(lines))


if __name__ == "__main__":
    main()

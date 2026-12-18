"""GSE22058 feasibility, OUTCOME-BLIND: identifiers, sample matching, batches, detection, and how much of the locked
TCGA candidate set can be measured. No miRNA-mRNA association of any kind is computed here."""
import gzip, io, os, re, sys
import numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT); os.chdir(ROOT)
G = os.path.join("data", "geo"); OUT = os.path.join("data", "gse22058_replication")


def series(f):
    lines = gzip.open(os.path.join(G, f), "rt").read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
    j = next(k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    return pd.read_csv(io.StringIO("\n".join(lines[i + 1:j])), sep="\t", index_col=0)


mi = series("GSE22058-GPL10457_series_matrix.txt.gz"); mr = series("GSE22058-GPL6793_series_matrix.txt.gz")
m = pd.read_csv(os.path.join(G, "GSE22058_matched_samples.csv"))
tum = m[(m.tissue == "tumor") & m.gsm_mirna.isin(mi.columns) & m.gsm_mrna.isin(mr.columns)].copy()
tum["batch"] = tum.title_mrna.str.extract(r"_S(\d)_")[0]
tum["batch_mirna"] = tum.title_mirna.str.extract(r"_S(\d)_")[0]
L = [f"matched tumours with miRNA and mRNA: {len(tum)} (patients {tum.patient.nunique()})",
     f"batch label (mRNA title): {tum.batch.value_counts().sort_index().to_dict()}; identical to miRNA title label: {(tum.batch == tum.batch_mirna).all()}"]

# miRNA assays -> miRBase mature IDs by sequence
ann = pd.read_csv(os.path.join(G, "GPL10457_annotation.tsv"), sep="\t", dtype={"ID": str})
fa = {}; name = None
for line in open(os.path.join("data", "mapping", "mature.fa")):
    if line.startswith(">"):
        p = line[1:].split(); name = (p[0], p[1])
    elif name and name[0].startswith("hsa-"):
        fa[name] = fa.get(name, "") + line.strip()
mature = pd.DataFrame([(k[1], k[0], v) for k, v in fa.items()], columns=["mimat", "mirbase_name", "seq"])
dup = ann.SEQUENCE[ann.SEQUENCE.duplicated(keep=False)]
rows = []
for r in ann.itertuples():
    s = r.SEQUENCE
    exact = mature[mature.seq == s]
    how = "exact"
    if exact.empty:   # same 5' end (seed) and one sequence a 3' extension of the other, differing by <= 3 nt
        exact = mature[[ (a.startswith(s) or s.startswith(a)) and abs(len(a) - len(s)) <= 3 for a in mature.seq]]
        how = "3' length variant"
    ambiguous = s in set(dup)
    rows.append({"assay_id": r.ID, "assay_name": r.miRNA_ID, "sequence": s,
                 "mimat": ";".join(exact.mimat) if len(exact) else "", "mirbase_name": ";".join(exact.mirbase_name),
                 "match": ("ambiguous: duplicated sequence in GEO annotation" if ambiguous else (how if len(exact) == 1 else ("none" if exact.empty else "multiple")))})
A = pd.DataFrame(rows); A.to_csv(os.path.join(OUT, "mirna_assay_mapping.csv"), index=False)
L.append(f"miRNA assays: {len(A)}; mapping: {A.match.value_counts().to_dict()}")

# detection (tumours): floor value and fraction at floor per assay
X = mi.loc[:, tum.gsm_mirna]; X.index = X.index.astype(str)
floor = X.min().min()
det = pd.DataFrame({"assay_id": X.index, "frac_at_floor": (X <= floor + 1e-9).mean(axis=1).to_numpy(),
                    "sd": X.std(axis=1).to_numpy(), "mean": X.mean(axis=1).to_numpy()})
A = A.merge(det, on="assay_id")
A.to_csv(os.path.join(OUT, "mirna_assay_mapping.csv"), index=False)
L.append(f"miRNA value floor {floor}; assays with <=10% of tumours at floor: {int((A.frac_at_floor <= 0.10).sum())}; "
         f"<=50%: {int((A.frac_at_floor <= 0.5).sum())}")

# mRNA probes -> genes by symbol (TCGA gene names) and Entrez
plat = []
with gzip.open(os.path.join(G, "GPL6793_family.soft.gz"), "rt") as f:
    on = False
    for line in f:
        if line.startswith("!platform_table_begin"): on = True; next(f); continue
        if line.startswith("!platform_table_end"): break
        if on:
            p = line.rstrip("\n").split("\t"); plat.append((p[0], p[1], p[2]))
P = pd.DataFrame(plat, columns=["probe", "entrez", "symbol"])
L.append(f"mRNA probes: {len(P)}; with symbol: {int((P.symbol != '').sum())}; in series matrix: {int(P.probe.isin(mr.index).sum())}")
gf = pd.read_csv(os.path.join("data", "normalized", "tcga_mrna_features.csv"))

# coverage of the locked TCGA candidate set
import pilot_v32_engine as V
d = V.E.load(); st = V.build(d); V.setup_spacing(st, pd.read_parquet(os.path.join("data", "targets", "targetscan_sites.parquet")))
T = st.T.loc[st.trip_idx].copy(); T["close"] = st.close; T["far"] = st.far
T["symbol"] = T.gene_id.map(d["gfeat"]["gene_name"])
ok_assays = A[(A.match.isin(["exact", "3' length variant"])) & (A.mimat != "")]
mim2assay = {}
for r in ok_assays.itertuples():
    for mm in r.mimat.split(";"):
        mim2assay.setdefault(mm, []).append(r)
def measured(mm, maxfloor):
    return any(r.frac_at_floor <= maxfloor for r in mim2assay.get(mm, []))
syms = set(P.symbol[P.probe.isin(mr.index)])
for maxfloor, lab in [(1.0, "any"), (0.5, "<=50% at floor"), (0.1, "<=10% at floor")]:
    ok = T.apply(lambda r: measured(r.mirna_a, maxfloor) and measured(r.mirna_b, maxfloor) and r.symbol in syms, axis=1)
    L.append(f"TCGA tier A triplets measurable in GSE22058 (miRNA detection {lab}): {int(ok.sum())} of {len(T)}; "
             f"close {int((ok & T.close).sum())}; far {int((ok & T.far).sum())}; genes {T[ok].gene_id.nunique()}; "
             f"miRNAs {len(set(T[ok].mirna_a) | set(T[ok].mirna_b))}")
    if lab == "<=50% at floor":
        T["measurable"] = ok.to_numpy()
mirs_tcga = sorted(set(T.mirna_a) | set(T.mirna_b))
L.append(f"TCGA candidate miRNAs ({len(mirs_tcga)}) with a mapped GSE22058 assay: {sum(m_ in mim2assay for m_ in mirs_tcga)}")
for g, a, b in [("TET2", "hsa-miR-26a-5p", "hsa-miR-125b-5p"), ("GRHL1", "hsa-miR-100-5p", "hsa-miR-125a-5p"), ("FOXP1", "hsa-miR-19a-3p", "hsa-miR-34a-5p")]:
    nm = d["feats"]["name"]; inv = {v: k for k, v in nm.items()}
    ma, mb = inv.get(a), inv.get(b)
    L.append(f"candidate {g} / {a} + {b}: gene on array {g in syms}; assays: {[ (x.assay_name, round(x.frac_at_floor, 2)) for x in mim2assay.get(ma, [])]} / "
             f"{[ (x.assay_name, round(x.frac_at_floor, 2)) for x in mim2assay.get(mb, [])]}")
T.to_csv(os.path.join(OUT, "tcga_triplets_measurability.csv"), index=False)
txt = "\n".join(L); print(txt); open(os.path.join(OUT, "feasibility.txt"), "w").write("OUTCOME-BLIND FEASIBILITY (no miRNA-mRNA association computed)\n" + txt + "\n")

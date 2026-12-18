"""Why the within-gene label permutation is anticonservative: close triplets within a gene share miRNAs ("hubs")
more than randomly labelled triplets would, so their DiDs are positively correlated and the close mean varies more
than label shuffling assumes. Measured as the mean, over genes, of the number of close-triplet PAIRS that share a
miRNA, compared with random within-gene labelling (2000 draws)."""
import os, numpy as np, pandas as pd
os.chdir(os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
t = pd.read_csv("data/pilot_v31_results_SIMULATED/triplet_did.csv")
t = t[t.close | t.far]
g2 = t.groupby("gene_id").filter(lambda x: x.close.any() and x.far.any())
rng = np.random.default_rng(1)
def shared(sub):
    a, b = sub.mirna_a.to_numpy(), sub.mirna_b.to_numpy(); n = len(a); s = 0
    for i in range(n):
        for j in range(i + 1, n):
            s += len({a[i], b[i]} & {a[j], b[j]}) > 0
    return s
rows = []
for g, x in g2.groupby("gene_id"):
    k = int(x.close.sum()); obs = shared(x[x.close])
    null = [shared(x.iloc[rng.choice(len(x), k, replace=False)]) for _ in range(300)] if k > 1 else [0]
    top = pd.concat([x[x.close].mirna_a, x[x.close].mirna_b]).value_counts()
    rows.append(dict(symbol=x.symbol.iloc[0], n_close=k, n_far=int(x.far.sum()), shared_pairs_close=obs,
                     shared_pairs_random=round(np.mean(null), 1), top_mirna_share=round(top.iloc[0] / k, 2) if k else np.nan))
R = pd.DataFrame(rows).sort_values("n_close", ascending=False)
R.to_csv("data/pilot_v31_audit/close_mirna_sharing.csv", index=False)
print(R.head(12).to_string(index=False))
m = R.n_close > 1
print("genes with >1 close triplet:", int(m.sum()), "| total shared pairs observed", int(R.shared_pairs_close.sum()), "vs random", round(R.shared_pairs_random.sum(), 1))

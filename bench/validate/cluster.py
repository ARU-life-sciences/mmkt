"""Hierarchical clustering of `mmkt enrich matrix` output, as the tutorial
(R: dist() = Euclidean, hclust() = complete linkage), on the tables.

    python3 cluster.py matrix.tsv raw.tsv

matrix.tsv: log2((count + 1) / N) per table; raw.tsv: the same with N = 1,
so count = 2^v - 1, from which the tutorial's own k-mer set is rebuilt
(count >= 100 in both tables of a pair and a raw 2x difference, in every
pair, k-mers missing anywhere dropped).
"""
import sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import pdist

pairs = [("chr12", "chr19"), ("chr20", "chr1"), ("chr11", "chr5")]
want = [{"chr20", "chr12", "chr11"}, {"chr19", "chr1", "chr5"}]


def report(label, X):
    """Clusters the columns of X (k-mers x tables) into two groups."""
    names = list(X.columns)
    Z = linkage(pdist(X.T.values, "euclidean"), "complete")
    groups = fcluster(Z, 2, "maxclust")
    got = [set(n for n, g in zip(names, groups) if g == i) for i in (1, 2)]
    ok = sorted(map(sorted, got)) == sorted(map(sorted, want))
    order = dendrogram(Z, labels=names, no_plot=True)["ivl"]
    print(f"{label}: {len(X):,} k-mers; clusters {[sorted(g) for g in got]}; leaf order {order}; "
          f"{'SEPARATES the subgenomes' if ok else 'does NOT separate the subgenomes'}")
    return ok


m = pd.read_csv(sys.argv[1], sep="\t", index_col=0).drop(columns="saturated")
raw = pd.read_csv(sys.argv[2], sep="\t", index_col=0).drop(columns="saturated")
counts = np.rint(np.exp2(raw) - 1).astype(np.int64)
print(f"kept by mmkt, normalised (max count >= 100, >= 2-fold in >= 1 pair): {len(m):,}")
print(f"kept by mmkt, raw counts (N = 1): {len(counts):,}; absent from at least one table: "
      f"{(counts == 0).any(axis=1).sum():,}; at the count cap: {(counts >= 32767).any(axis=1).sum():,}")
ok = report("mmkt, log2 normalised", m)
ok &= report("mmkt, raw counts", counts)
# the tutorial's set: per-side floor >= 100, raw 2x, complete cases
keep = np.ones(len(counts), bool)
for a, b in pairs:
    ca, cb = counts[a], counts[b]
    keep &= (ca >= 100) & (cb >= 100) & ((ca > 2 * cb) | (cb > 2 * ca))
tut = counts[keep]
print(f"tutorial filter (both sides >= 100, raw 2x, all pairs, no missing data): {len(tut):,} k-mers "
      f"(a subset of the raw-count run's {len(counts):,})")
if len(tut) >= 2:
    report("tutorial set, raw counts", tut)
sys.exit(0 if ok else 1)

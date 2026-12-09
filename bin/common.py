"""Shared helpers: loading, diversity indices, clustering, tree utilities."""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


def load(summary, *dists):
    """Summary + distance matrices restricted to the samples present in all of them (same order)."""
    s = pd.read_csv(summary, sep="\t", dtype={"ST": str, "year": "Int64"})
    mats = [pd.read_csv(d, sep="\t", index_col=0) for d in dists]
    ids = [i for i in s["sample"] if all(i in m.index for m in mats)]
    s = s.set_index("sample").loc[ids].reset_index()
    return (s, *[m.loc[ids, ids] for m in mats])


def simpson(labels):
    """Simpson's index of diversity (Hunter & Gaston 1988) with 95 % CI (Grundmann et al. 2001)."""
    n = np.asarray(pd.Series(labels).value_counts(), dtype=float)
    N = n.sum()
    if N < 2:
        return np.nan, np.nan, np.nan
    d = 1 - (n * (n - 1)).sum() / (N * (N - 1))
    pi = n / N
    var = 4 / N * ((pi ** 3).sum() - (pi ** 2).sum() ** 2)
    h = 2 * np.sqrt(max(var, 0))
    return d, max(d - h, 0), min(d + h, 1)


def single_linkage(D, threshold):
    """Cluster ids from single-linkage on a square distance DataFrame; pairs <= threshold join."""
    if len(D) < 2:
        return pd.Series(1, index=D.index)
    Z = linkage(squareform(D.values.astype(float), checks=False), method="single")
    return pd.Series(fcluster(Z, t=threshold + 0.5, criterion="distance"), index=D.index)


def upper(D):
    i, j = np.triu_indices(len(D), 1)
    return D.values[i, j], i, j


def adjusted_wallace(a, b):
    """Adjusted Wallace coefficient AW(a->b): P(same in b | same in a), corrected for chance (Severiano 2011)."""
    a, b = pd.Series(a).astype(str).values, pd.Series(b).astype(str).values
    n = len(a)
    i, j = np.triu_indices(n, 1)
    sa, sb = a[i] == a[j], b[i] == b[j]
    if sa.sum() == 0:
        return np.nan
    w = (sa & sb).sum() / sa.sum()
    wi = sb.mean()  # expected under independence
    return (w - wi) / (1 - wi) if wi < 1 else np.nan


# ---------------------------------------------------------------- trees
def read_tree(path, drop=("Reference",)):
    from Bio import Phylo
    t = Phylo.read(path, "newick")
    for name in drop:
        for c in list(t.find_clades(name=name)):
            t.prune(c)
    t.root_at_midpoint()
    # collapse zero-length internal branches (arbitrary resolution of identical sequences)
    for c in [c for c in t.get_nonterminals() if c is not t.root and (c.branch_length or 0) < 1e-5]:
        t.collapse(c)
    t.ladderize(reverse=True)
    return t


def splits(tree, taxa):
    """Non-trivial bipartitions, canonicalised so the side without the first taxon is stored."""
    taxa = sorted(taxa)
    ref, full = taxa[0], frozenset(taxa)
    out = set()
    for c in tree.get_nonterminals():
        side = frozenset(t.name for t in c.get_terminals()) & full
        if ref in side:
            side = full - side
        if 1 < len(side) < len(full) - 1:
            out.add(side)
    return out


def robinson_foulds(t1, t2):
    """Normalised RF distance on the shared taxa (0 = identical topology, 1 = no shared split)."""
    taxa = {x.name for x in t1.get_terminals()} & {x.name for x in t2.get_terminals()}
    a, b = splits(t1, taxa), splits(t2, taxa)
    return len(a ^ b) / (len(a) + len(b)) if (a or b) else 0.0, len(a), len(b), len(taxa), len(a & b)


def cophenetic(tree, ids):
    """Patristic distance matrix for the given tip order."""
    tips = {t.name: t for t in tree.get_terminals()}
    depth = tree.depths()
    M = np.zeros((len(ids), len(ids)))
    for i, a in enumerate(ids):
        for j in range(i + 1, len(ids)):
            b = ids[j]
            m = tree.common_ancestor(tips[a], tips[b])
            M[i, j] = M[j, i] = depth[tips[a]] + depth[tips[b]] - 2 * depth[m]
    return M

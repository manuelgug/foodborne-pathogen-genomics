#!/usr/bin/env python3
"""Q1. How much genetic diversity exists among Salmonella isolates from different sources?

- serovar composition and Simpson's diversity (serovar / ST / cgMLST cluster), rarefied to the smallest source
- within-source pairwise core-SNP distances (permutation test on the mean)
- cross-source genomic links (cgMLST <= link_threshold alleles) and nearest-neighbour source of human isolates
- geographic origin
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import load, simpson, single_linkage, upper
from plotstyle import (CAT20, OTHER, SOURCE_COLORS, SOURCE_LABELS, SOURCE_ORDER, apply_style, category_colors,
                       panel_label)

ap = argparse.ArgumentParser()
ap.add_argument("--summary", required=True)
ap.add_argument("--cgmlst", required=True)
ap.add_argument("--snp", required=True)
ap.add_argument("--cluster_threshold", type=int, default=10)
ap.add_argument("--link_threshold", type=int, default=10)
ap.add_argument("--n_rarefy", type=int, default=1000)
ap.add_argument("--seed", type=int, default=42)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)

s, CG, SNP = load(a.summary, a.cgmlst, a.snp)
s["cg_cluster"] = single_linkage(CG, a.cluster_threshold).values
srcs = [x for x in SOURCE_ORDER if x in set(s.source)]
nmin = s.source.value_counts().min()
log = open("q1_summary.txt", "w")


def say(*x):
    print(*x)
    print(*x, file=log)


say(f"n = {len(s)} isolates; smallest source n = {nmin}; cgMLST clusters at <= {a.cluster_threshold} alleles")

# ---- diversity per source (full + rarefied)
rows = []
for src in srcs:
    g = s[s.source == src]
    for lev in ["serovar", "ST", "cg_cluster"]:
        d, lo, hi = simpson(g[lev])
        rare = [len(set(g[lev].sample(nmin, random_state=int(rng.integers(1e9))))) for _ in range(a.n_rarefy)]
        rows.append({"source": src, "level": lev, "n": len(g), "types": g[lev].nunique(), "simpson": d,
                     "ci_low": lo, "ci_high": hi, f"rarefied_types_n{nmin}": np.mean(rare),
                     "rarefied_lo": np.percentile(rare, 2.5), "rarefied_hi": np.percentile(rare, 97.5)})
div = pd.DataFrame(rows)
# within-source mean pairwise core-SNP distance + permutation test (labels shuffled)
vals, ii, jj = upper(SNP)
lab = s.source.values


def within_means(labels):
    same = labels[ii] == labels[jj]
    return {x: vals[same & (labels[ii] == x)].mean() for x in srcs}


obs = within_means(lab)
perm = np.array([[within_means(rng.permutation(lab))[x] for x in srcs] for _ in range(999)])
for k, x in enumerate(srcs):
    p_low = (1 + (perm[:, k] <= obs[x]).sum()) / 1000   # less diverse than random
    p_high = (1 + (perm[:, k] >= obs[x]).sum()) / 1000
    div.loc[div.source == x, "mean_within_snp"] = obs[x]
    div.loc[div.source == x, "p_less_diverse"] = p_low
    div.loc[div.source == x, "p_more_diverse"] = p_high
div.to_csv("q1_diversity.tsv", sep="\t", index=False)
say(div[div.level == "serovar"][["source", "n", "types", "simpson", "mean_within_snp", "p_less_diverse",
                                  "p_more_diverse"]].round(3).to_string(index=False))
say(f"overall mean pairwise core-SNP distance: {vals.mean():.0f}")

# ---- cross-source links + nearest neighbours
cgv, ci, cj = upper(CG)
close = cgv <= a.link_threshold
links = pd.DataFrame({"a": s["sample"].values[ci[close]], "b": s["sample"].values[cj[close]],
                      "source_a": lab[ci[close]], "source_b": lab[cj[close]], "cgmlst_alleles": cgv[close],
                      "snps": SNP.values[ci[close], cj[close]], "serovar": s.serovar.values[ci[close]]})
links.to_csv("q1_close_pairs.tsv", sep="\t", index=False)
L = pd.DataFrame(0, index=srcs, columns=srcs)
for _, r in links.iterrows():
    L.loc[r.source_a, r.source_b] += 1
    if r.source_a != r.source_b:
        L.loc[r.source_b, r.source_a] += 1
cross = links[links.source_a != links.source_b]
say(f"\n{len(links)} isolate pairs within <= {a.link_threshold} cgMLST alleles; {len(cross)} cross-source")
if len(cross):
    say(cross.groupby(["serovar", "source_a", "source_b"]).size().rename("pairs").reset_index().to_string(index=False))

# nearest non-self neighbour (SNP) for every isolate -> source of that neighbour
S = SNP.values.astype(float).copy()
np.fill_diagonal(S, np.inf)
nn = S.argmin(1)
s["nn_source"], s["nn_snps"] = lab[nn], S[np.arange(len(s)), nn]
nn_tab = pd.crosstab(s.source, s.nn_source).reindex(index=srcs, columns=srcs, fill_value=0)
nn_tab.to_csv("q1_nearest_neighbour_source.tsv", sep="\t")
say("\nnearest-neighbour source (rows: isolate source):\n" + nn_tab.to_string())
s[["sample", "source", "serovar", "ST", "cg_cluster", "nn_source", "nn_snps"]].to_csv(
    "q1_isolate_clusters.tsv", sep="\t", index=False)

# ---- figure
apply_style()
fig = plt.figure(figsize=(16, 9.5))
gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.55)
lab_names = [SOURCE_LABELS[x] for x in srcs]

ax = fig.add_subplot(gs[0, 0])
cmap, top = category_colors(s.serovar, top=12)
comp = pd.crosstab(s.source, s.serovar.where(s.serovar.isin(top), "Other")).reindex(srcs)
comp = comp[top + (["Other"] if "Other" in comp else [])]
frac = comp.div(comp.sum(1), axis=0)
left = np.zeros(len(srcs))
for sv in frac.columns:
    ax.barh(range(len(srcs)), frac[sv], left=left, color=cmap.get(sv, OTHER), edgecolor="white", lw=0.5, label=sv)
    left += frac[sv].values
ax.set_yticks(range(len(srcs)), [f"{n} (n={comp.loc[x].sum()})" for x, n in zip(srcs, lab_names)])
ax.invert_yaxis()
ax.set(xlabel="Fraction of isolates", title="Serovar composition", xlim=(0, 1))
ax.legend(ncol=1, fontsize=7.2, bbox_to_anchor=(1.0, 1.02), loc="upper left", handlelength=1, borderaxespad=0)
panel_label(ax, "a")

ax = fig.add_subplot(gs[0, 1])
ax.set_position(ax.get_position().translated(0.03, 0))
w = 0.26
for k, (lev, name) in enumerate([("serovar", "Serovar"), ("ST", "7-locus ST"),
                                 ("cg_cluster", f"cgMLST cluster (≤{a.cluster_threshold})")]):
    d = div[div.level == lev].set_index("source").loc[srcs]
    x = np.arange(len(srcs)) + (k - 1) * w
    ax.bar(x, d[f"rarefied_types_n{nmin}"], w, color=["#bdd7e7", "#6baed6", "#2171b5"][k], label=name)
    ax.errorbar(x, d[f"rarefied_types_n{nmin}"], yerr=[d[f"rarefied_types_n{nmin}"] - d.rarefied_lo,
                d.rarefied_hi - d[f"rarefied_types_n{nmin}"]], fmt="none", ecolor="#444", lw=0.8, capsize=1.5)
ax.axhline(nmin, ls=":", c="#999", lw=0.8)
ax.set_xticks(range(len(srcs)), lab_names, rotation=30, ha="right")
ax.set(ylabel=f"Distinct types in {nmin} isolates (rarefied)", title="Type richness by source", ylim=(0, nmin * 1.3))
ax.legend(fontsize=7.5, loc="upper center", ncol=3, handlelength=1, columnspacing=0.8)
panel_label(ax, "b")

ax = fig.add_subplot(gs[0, 2])
data = [vals[(lab[ii] == x) & (lab[jj] == x)] for x in srcs]
parts = ax.violinplot([np.log10(d + 1) for d in data], showextrema=False, widths=0.8)
for pc, x in zip(parts["bodies"], srcs):
    pc.set_facecolor(SOURCE_COLORS[x]); pc.set_alpha(0.75); pc.set_edgecolor("none")
ax.scatter(range(1, len(srcs) + 1), [np.log10(np.median(d) + 1) for d in data], c="white", ec="black", s=22, zorder=3)
ax.axhline(np.log10(vals.mean() + 1), ls="--", c="#999", lw=0.8)
ax.set_yticks(np.log10(np.array([1, 10, 100, 1000, 10000, 30000]) + 1), ["0", "10", "100", "1k", "10k", "30k"])
ax.set_xticks(range(1, len(srcs) + 1), lab_names, rotation=30, ha="right")
ax.set(ylabel="Pairwise core-SNP distance", title="Within-source genetic distance")
panel_label(ax, "c")

ax = fig.add_subplot(gs[1, 0])
M = L.values.astype(float)
im = ax.imshow(np.where(M > 0, M, np.nan), cmap="Reds", vmin=0)
for i in range(len(srcs)):
    for j in range(len(srcs)):
        ax.text(j, i, int(M[i, j]), ha="center", va="center", fontsize=8, color="black" if M[i, j] < M.max() * 0.6 else "white")
ax.set_xticks(range(len(srcs)), lab_names, rotation=35, ha="right")
ax.set_yticks(range(len(srcs)), lab_names)
ax.spines[:].set_visible(False)
ax.set_title(f"Isolate pairs ≤ {a.link_threshold} cgMLST alleles apart")
panel_label(ax, "d")

ax = fig.add_subplot(gs[1, 1])
ax.set_position(ax.get_position().translated(0.03, 0))
nf = nn_tab.div(nn_tab.sum(1), axis=0)
left = np.zeros(len(srcs))
for x in srcs:
    ax.barh(range(len(srcs)), nf[x], left=left, color=SOURCE_COLORS[x], edgecolor="white", lw=0.5, label=SOURCE_LABELS[x])
    left += nf[x].values
ax.set_yticks(range(len(srcs)), lab_names)
ax.invert_yaxis()
ax.set(xlabel="Fraction of isolates", title="Source of each isolate's closest genome", xlim=(0, 1))
ax.legend(fontsize=7.2, ncol=3, bbox_to_anchor=(0.5, -0.16), loc="upper center")
panel_label(ax, "e")

ax = fig.add_subplot(gs[1, 2])
geo = pd.crosstab(s.country, s.source).reindex(columns=srcs, fill_value=0)
geo = geo.loc[geo.sum(1).sort_values(ascending=False).index[:10]]
im = ax.imshow(np.log1p(geo.values), cmap="Blues", aspect="auto")
for i in range(geo.shape[0]):
    for j in range(geo.shape[1]):
        v = geo.values[i, j]
        if v:
            ax.text(j, i, v, ha="center", va="center", fontsize=7.5, color="white" if v > geo.values.max() * 0.3 else "black")
ax.set_xticks(range(len(srcs)), lab_names, rotation=35, ha="right")
ax.set_yticks(range(len(geo)), geo.index)
ax.spines[:].set_visible(False)
ax.set_title("Geographic origin (top 10 countries)")
panel_label(ax, "f")
fig.suptitle("Q1 · Genetic diversity of Salmonella enterica by isolation source", x=0.08, ha="left",
             fontsize=13, fontweight="bold", y=0.95)
fig.savefig("q1_sources.png")

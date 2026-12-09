#!/usr/bin/env python3
"""Core-SNP ML tree annotated with source, serovar, ST and acquired AMR determinants (grouped by drug class)."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import read_tree
from plotstyle import CAT20, OTHER, SOURCE_COLORS, SOURCE_LABELS, SOURCE_ORDER, TEXT2, apply_style, category_colors

ap = argparse.ArgumentParser()
ap.add_argument("--summary", required=True)
ap.add_argument("--amr", required=True)
ap.add_argument("--tree", required=True)
ap.add_argument("--min_carriers", type=int, default=2)
a = ap.parse_args()

t = read_tree(a.tree)
s = pd.read_csv(a.summary, sep="\t", dtype={"ST": str}).set_index("sample")
tips = [c.name for c in t.get_terminals() if c.name in s.index]
s = s.loc[tips]
amr = pd.read_csv(a.amr, sep="\t")
amr = amr[~amr.intrinsic & amr["sample"].isin(tips)]
X = pd.crosstab(amr["sample"], amr.element).reindex(tips, fill_value=0).clip(upper=1)
X = X.loc[:, X.sum() >= a.min_carriers]
cls = amr.drop_duplicates("element").set_index("element")["class"]
order = sorted(X.columns, key=lambda e: (cls[e], -X[e].sum()))
X = X[order]

# --- layout
depth = t.depths(unit_branch_lengths=False)
ypos = {c.name: i for i, c in enumerate(t.get_terminals())}


def y_of(c):
    if c.is_terminal():
        return ypos[c.name]
    v = np.mean([y_of(ch) for ch in c.clades])
    ypos[id(c)] = v
    return v


y_of(t.root)
ymap = lambda c: ypos[c.name] if c.is_terminal() else ypos[id(c)]
xmax = max(depth.values())
n = len(tips)

apply_style()
H = max(10, n * 0.105)
fig = plt.figure(figsize=(17, H))
W = [4.2, 0.22, 0.22, 0.32, 0.9, 0.08] + [0.155] * X.shape[1]
gs = fig.add_gridspec(1, len(W), width_ratios=W, wspace=0.03)
ax = fig.add_subplot(gs[0])
for c in t.find_clades():
    x, y = depth[c], ymap(c)
    for ch in c.clades:
        ax.plot([x, depth[ch]], [ymap(ch)] * 2, c="#333", lw=0.7, solid_capstyle="butt")
    if c.clades:
        ys = [ymap(ch) for ch in c.clades]
        ax.plot([x, x], [min(ys), max(ys)], c="#333", lw=0.7)
        if c.confidence is not None and c.confidence >= 80 and len(c.get_terminals()) >= 4:
            ax.scatter(x, y, s=6, c="black", zorder=3, lw=0)
for name in tips:
    ax.scatter(depth[t.find_any(name=name)], ypos[name], s=9, c=SOURCE_COLORS[s.loc[name, "source"]], lw=0, zorder=4)
    ax.plot([depth[t.find_any(name=name)], xmax * 1.02], [ypos[name]] * 2, c="#e3e3e3", lw=0.4, zorder=0)
ax.set_ylim(n - 0.5, -0.5)
ax.set_xlim(-xmax * 0.02, xmax * 1.02)
ax.axis("off")
sb = round(xmax / 5, 2) or xmax / 5
ax.plot([0, sb], [n + 0.8] * 2, c="black", lw=1.2, clip_on=False)
ax.text(sb / 2, n + 1.4, f"{sb:g} substitutions / variable site", ha="center", va="top", fontsize=7.5)
fig.text(0.125, 0.995, "Core-genome SNP phylogeny (IQ-TREE, midpoint-rooted; ● SH-aLRT ≥ 80 %)", fontsize=10.5,
         fontweight="bold", va="bottom", transform=fig.transFigure)

# --- strips
scol, top = category_colors(s.serovar, top=14)
strips = [("Source", s.source.map(SOURCE_COLORS)), ("Serovar", s.serovar.map(lambda v: scol.get(v, OTHER)))]
for k, (lab, colors) in enumerate(strips):
    sa = fig.add_subplot(gs[k + 1], sharey=ax)
    for i, c in enumerate(colors):
        sa.add_patch(Rectangle((0, i - 0.5), 1, 1, color=c, lw=0))
    sa.set_xlim(0, 1)
    sa.axis("off")
    sa.text(0.5, -1.0, lab, rotation=90, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
# ST labels (first tip of each run) + serovar block names
sv, st = s.serovar.values, s.ST.astype(str).values
sa = fig.add_subplot(gs[3], sharey=ax)
sa.axis("off")
sa.text(0.5, -1.0, "ST", rotation=90, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
for i, x in enumerate(st):
    if i == 0 or x != st[i - 1]:
        sa.text(0.9, i, x.replace("novel/incomplete", "nov."), va="center", ha="right", fontsize=5.5, color="#444")
sa.set_xlim(0, 1)
sb_ax = fig.add_subplot(gs[4], sharey=ax)
sb_ax.axis("off")
start = 0
for i in range(1, n + 1):
    if i == n or sv[i] != sv[start]:
        if i - start >= 3:
            sb_ax.plot([0.03, 0.03], [start - 0.3, i - 0.7], c=scol.get(sv[start], "#999"), lw=2)
            sb_ax.text(0.08, (start + i - 1) / 2, sv[start], va="center", fontsize=7, style="italic", color=TEXT2)
        start = i
sb_ax.set_xlim(0, 1)

# --- AMR matrix
classes = [cls[e] for e in X.columns]
ucls = list(dict.fromkeys(classes))
ccol = {c: CAT20[i % len(CAT20)] for i, c in enumerate(ucls)}
for j, e in enumerate(X.columns):
    ma = fig.add_subplot(gs[6 + j], sharey=ax)
    for i, v in enumerate(X[e].values):
        ma.add_patch(Rectangle((0.08, i - 0.45), 0.84, 0.9, color=ccol[cls[e]] if v else "#f3f3f3", lw=0))
    ma.set_xlim(0, 1)
    ma.axis("off")
    ma.text(0.5, -1.0, e, rotation=90, ha="center", va="bottom", fontsize=7.2, style="italic")
fig.text(0.62, 0.995, "Acquired AMR determinants (AMRFinderPlus)", fontsize=10.5, fontweight="bold", va="bottom",
         transform=fig.transFigure)

h1 = [plt.Line2D([], [], marker="s", ls="", ms=8, color=SOURCE_COLORS[x], label=SOURCE_LABELS[x])
      for x in SOURCE_ORDER if x in set(s.source)]
h2 = [plt.Line2D([], [], marker="s", ls="", ms=8, color=scol[x], label=x) for x in top] + \
     [plt.Line2D([], [], marker="s", ls="", ms=8, color=OTHER, label="other")]
h3 = [plt.Line2D([], [], marker="s", ls="", ms=8, color=ccol[c], label=c.lower()) for c in ucls]
l1 = fig.legend(handles=h1, title="Source", loc="upper left", bbox_to_anchor=(0.125, 0.06 - 0.0), ncol=2, fontsize=8)
l2 = fig.legend(handles=h2, title="Serovar (SISTR)", loc="upper left", bbox_to_anchor=(0.3, 0.06), ncol=3, fontsize=8)
l3 = fig.legend(handles=h3, title="Drug class", loc="upper left", bbox_to_anchor=(0.6, 0.06), ncol=3, fontsize=8)
for l in (l1, l2, l3):
    l.get_title().set_fontweight("bold")
fig.savefig("phylogeny_amr.png", dpi=220)
s.assign(tree_order=range(n)).to_csv("phylogeny_tip_order.tsv", sep="\t")

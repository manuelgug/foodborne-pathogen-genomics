#!/usr/bin/env python3
"""Draw the workflow as a metro map -> docs/img/metro_map.{png,svg}"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

TEXT, TEXT2 = "#191919", "#666666"
C = {"amr": "#D55E00", "typing": "#E69F00", "main": "#0072B2", "phylo": "#009E73", "mlst": "#8e6bbf"}
Y = {"amr": 3.0, "typing": 1.5, "main": 0.0, "phylo": -1.5, "mlst": -3.0}
LW = 7

fig, ax = plt.subplots(figsize=(19, 10.3))
ax.set_xlim(-0.9, 17.4)
ax.set_ylim(-5.0, 4.9)
ax.axis("off")
ax.set_aspect("equal")


def line(xs, y, c, dy=0.0):
    ax.plot(xs, [y + dy] * len(xs), c=c, lw=LW, solid_capstyle="round", zorder=1)


def bend(x0, y0, x1, y1, c):
    """horizontal -> 45° -> horizontal connector"""
    ax.plot([x0, x0 + 0.3, x1], [y0, y0, y1], c=c, lw=LW, solid_joinstyle="round", solid_capstyle="round",
            zorder=1)


def station(x, y, r=0.17):
    ax.add_patch(plt.Circle((x, y), r, fc="white", ec=TEXT, lw=2.2, zorder=3))


def pill(x, y0, y1, w=0.42):
    ax.add_patch(FancyBboxPatch((x - w / 2, y0 - w / 2), w, (y1 - y0) + w,
                                boxstyle=f"round,pad=0,rounding_size={w / 2}", fc="white", ec=TEXT, lw=2.2, zorder=3))


def label(x, y, title, tool, where="above", dx=0):
    if where == "above":
        yt, yl, va = y + 0.62, y + 0.30, "bottom"
    else:
        yt, yl, va = y - 0.30, y - 0.66, "top"
    ax.text(x + dx, yt, title, ha="center", va=va, fontsize=10.2, fontweight="bold", color=TEXT, zorder=4)
    ax.text(x + dx, yl, tool, ha="center", va=va, fontsize=8.6, color=TEXT2, style="italic", zorder=4)


XQC, XINT, XOUT = 4.6, 13.1, 15.6
# trunk: isolates -> download -> QC/species ID
line([-0.3, XQC], Y["main"], C["main"])
# branches from the QC pill to the integration pill
bend(XQC, Y["main"], 6.6, Y["amr"], C["amr"]); line([6.6, XINT], Y["amr"], C["amr"])
bend(XQC, Y["main"], 6.6, Y["typing"], C["typing"]); line([6.6, XINT], Y["typing"], C["typing"])
line([XQC, XINT], Y["main"], C["main"])
bend(XQC, Y["main"], 6.6, Y["phylo"], C["phylo"]); line([6.6, XINT], Y["phylo"], C["phylo"])
bend(XQC, Y["main"], 6.6, Y["mlst"], C["mlst"]); line([6.6, XINT], Y["mlst"], C["mlst"])
# outputs
for k in ["amr", "typing", "main", "phylo"]:
    line([XINT, XOUT], Y[k], C[k])

# stations
station(-0.3, 0); label(-0.3, 0, "Isolate sampling", "NCBI Pathogen Detection\n6 sources × 25, seed 42", "below")
station(1.5, 0); label(1.5, 0, "Genome download", "NCBI Datasets", "above")
pill(3.05, Y["main"], Y["main"]); label(3.05, 0, "Genome QC", "QUAST · CheckM2", "below")
pill(XQC, Y["main"], Y["main"]); label(XQC, 0, "Species ID", "fastANI ≥ 95 %", "above", dx=-0.45)

for x, t, tool in [(7.4, "Annotation", "Bakta (light DB)"), (10.0, "AMR genes + mutations", "AMRFinderPlus --organism Salmonella")]:
    station(x, Y["amr"]); label(x, Y["amr"], t, tool)
for x, t, tool in [(7.4, "Serovar", "SISTR"), (9.2, "7-locus MLST", "mlst (PubMLST Achtman)"),
                   (11.2, "cgMLST", "chewBBACA (≥95 % loci)")]:
    station(x, Y["typing"]); label(x, Y["typing"], t, tool)
station(8.5, Y["main"]); label(8.5, 0, "Source metadata", "host · IFSAC · country · year", "above")
for x, t, tool in [(7.4, "Core-genome SNPs", "Snippy --ctgs vs LT2"), (9.6, "Core alignment", "snippy-core · snp-dists"),
                   (11.6, "ML phylogeny", "IQ-TREE 3 · SH-aLRT")]:
    station(x, Y["phylo"]); label(x, Y["phylo"], t, tool, "below")
for x, t, tool in [(7.4, "MLST alleles", "concatenated 7 loci"), (9.6, "Alignment", "MAFFT"),
                   (11.6, "MLST phylogeny", "IQ-TREE 3, ModelFinder")]:
    station(x, Y["mlst"]); label(x, Y["mlst"], t, tool, "below")
pill(XINT, Y["mlst"], Y["amr"]); ax.text(XINT, Y["amr"] + 0.62, "Integration", ha="center", va="bottom",
                                          fontsize=10.2, fontweight="bold")
ax.text(XINT, Y["amr"] + 0.3, "collate.py", ha="center", va="bottom", fontsize=8.6, color=TEXT2, style="italic")

for k, t, tool in [("amr", "Q3 · AMR × lineage", "PERMANOVA · Fisher · clustering"),
                   ("typing", "Q2 · MLST vs cgMLST", "Wallace · Simpson · RF"),
                   ("main", "Q1 · Diversity by source", "rarefied richness · links"),
                   ("phylo", "Annotated phylogeny", "tree + AMR heatmap")]:
    station(XOUT, Y[k], r=0.2)
    ax.text(XOUT + 0.35, Y[k] + 0.12, t, ha="left", va="bottom", fontsize=10.2, fontweight="bold")
    ax.text(XOUT + 0.35, Y[k] - 0.08, tool, ha="left", va="top", fontsize=8.6, color=TEXT2, style="italic")

# section brackets
for x0, x1, name in [(-0.8, 5.2, "1 · Genomes & QC"), (5.6, 12.4, "2 · Annotation, typing & phylogenetics"),
                     (12.7, 17.3, "3 · Biological questions")]:
    ax.plot([x0, x1], [-4.55, -4.55], c="#cccccc", lw=1.2)
    ax.text((x0 + x1) / 2, -4.68, name, ha="center", va="top", fontsize=10, color=TEXT2, fontweight="bold")
for i, (k, t) in enumerate([("main", "metadata / QC"), ("amr", "annotation & AMR"), ("typing", "sequence typing"),
                            ("phylo", "core-SNP phylogeny"), ("mlst", "MLST phylogeny")]):
    ax.plot([0.0 + i * 2.7, 0.45 + i * 2.7], [4.55, 4.55], c=C[k], lw=LW, solid_capstyle="round")
    ax.text(0.6 + i * 2.7, 4.55, t, va="center", fontsize=9.5)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "img")
os.makedirs(out, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(out, f"metro_map.{ext}"), dpi=200, bbox_inches="tight", facecolor="white")

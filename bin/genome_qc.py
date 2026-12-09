#!/usr/bin/env python3
"""Merge QUAST + CheckM2 + fastANI, apply QC thresholds, write genome_qc.tsv, pass.txt and genome_qc.png."""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

from plotstyle import SOURCE_COLORS, SOURCE_LABELS, SOURCE_ORDER, apply_style, panel_label

ap = argparse.ArgumentParser()
for k in ["isolates", "quast", "checkm2", "fastani", "refs"]:
    ap.add_argument(f"--{k}", required=True)
ap.add_argument("--min_completeness", type=float, default=95)
ap.add_argument("--max_contamination", type=float, default=5)
ap.add_argument("--max_contigs", type=int, default=300)
ap.add_argument("--min_n50", type=int, default=25000)
ap.add_argument("--genome_size", default="4.3e6-5.6e6")
ap.add_argument("--min_ani", type=float, default=95)
a = ap.parse_args()

iso = pd.read_csv(a.isolates, sep="\t", dtype=str)
iso["sample"] = iso.asm_acc.str.replace(".", "_", regex=False)
q = pd.read_csv(a.quast, sep="\t").rename(columns={"Assembly": "sample", "# contigs": "contigs",
                                                   "Total length": "length", "GC (%)": "gc"})
df = iso[["sample", "source"]].merge(q[["sample", "contigs", "length", "N50", "gc"]], on="sample", how="left")

if os.path.basename(a.checkm2).startswith("NO_FILE"):
    df["completeness"], df["contamination"] = np.nan, np.nan
else:
    c = pd.read_csv(a.checkm2, sep="\t").rename(columns={"Name": "sample", "Completeness": "completeness",
                                                         "Contamination": "contamination"})
    df = df.merge(c[["sample", "completeness", "contamination"]], on="sample", how="left")

refs = pd.read_csv(a.refs, sep="\t")
refs["ref"] = refs.accession.str.replace(".", "_", regex=False)
ani = pd.read_csv(a.fastani, sep="\t", header=None, names=["q", "r", "ani", "frag", "total"])
ani["sample"] = ani.q.map(lambda p: os.path.basename(p).rsplit(".", 1)[0])
ani["ref"] = ani.r.map(lambda p: os.path.basename(p).rsplit(".", 1)[0])
ani = ani.merge(refs[["ref", "label", "role"]], on="ref")
sp = ani[ani.role == "species_ref"].groupby("sample").ani.max().rename("ani_s_enterica")
bong = ani[ani.label.str.contains("bongori")].groupby("sample").ani.max().rename("ani_s_bongori")
df = df.merge(sp, on="sample", how="left").merge(bong, on="sample", how="left")

lo, hi = map(float, a.genome_size.split("-"))
checks = {
    "not_downloaded": df.length.isna(),
    f"contigs>{a.max_contigs}": df.contigs > a.max_contigs,
    f"N50<{a.min_n50}": df.N50 < a.min_n50,
    "genome_size": ~df.length.between(lo, hi) & df.length.notna(),
    f"completeness<{a.min_completeness}": df.completeness < a.min_completeness,
    f"contamination>{a.max_contamination}": df.contamination > a.max_contamination,
    f"ANI<{a.min_ani}": df.ani_s_enterica.fillna(0) < a.min_ani,
}
df["qc_fail"] = [";".join(k for k, m in checks.items() if m.iloc[i]) for i in range(len(df))]
df["qc_pass"] = df.qc_fail.eq("")
df.to_csv("genome_qc.tsv", sep="\t", index=False)
df.loc[df.qc_pass, "sample"].to_csv("pass.txt", index=False, header=False)
print(f"{df.qc_pass.sum()}/{len(df)} genomes pass QC")
print(df.loc[~df.qc_pass, ["sample", "qc_fail"]].to_string(index=False))

# ---- figure
apply_style()
fig, axs = plt.subplots(1, 4, figsize=(15, 3.6), gridspec_kw={"wspace": 0.38})
col = df.source.map(SOURCE_COLORS)
ec = np.where(df.qc_pass, "none", "black")
ax = axs[0]
ax.scatter(df.length / 1e6, df.contigs, c=col, s=18, edgecolor=ec, lw=0.8)
ax.axhline(a.max_contigs, ls="--", c="#999", lw=0.8)
for v in (lo, hi):
    ax.axvline(v / 1e6, ls="--", c="#999", lw=0.8)
ax.set(xlabel="Assembly length (Mb)", ylabel="Contigs (≥ 500 bp)", title="Assembly size & fragmentation")
ax = axs[1]
ax.scatter(df.N50 / 1e3, df.gc, c=col, s=18, edgecolor=ec, lw=0.8)
ax.axvline(a.min_n50 / 1e3, ls="--", c="#999", lw=0.8)
ax.set(xscale="log", xlabel="N50 (kb)", ylabel="GC (%)", title="Contiguity")
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax = axs[2]
if df.completeness.notna().any():
    ax.scatter(df.completeness, df.contamination, c=col, s=18, edgecolor=ec, lw=0.8)
    ax.axvline(a.min_completeness, ls="--", c="#999", lw=0.8)
    ax.axhline(a.max_contamination, ls="--", c="#999", lw=0.8)
ax.set(xlabel="CheckM2 completeness (%)", ylabel="CheckM2 contamination (%)", title="Completeness / contamination")
ax = axs[3]
for i, (lab, colname) in enumerate([("S. enterica\n(LT2, CT18)", "ani_s_enterica"), ("S. bongori", "ani_s_bongori")]):
    y = df[colname]
    x = i + np.random.default_rng(1).uniform(-0.18, 0.18, len(y))
    ax.scatter(x, y, c=col, s=14, edgecolor=ec, lw=0.8)
ax.axhline(a.min_ani, ls="--", c="#999", lw=0.8)
ax.set_xticks([0, 1], ["S. enterica\n(LT2, CT18)", "S. bongori"], style="italic")
ax.set(ylabel="fastANI (%)", title="Species identification", xlim=(-0.6, 1.6))
for ax, l in zip(axs, "abcd"):
    panel_label(ax, l)
h = [plt.Line2D([], [], marker="o", ls="", color=SOURCE_COLORS[s], label=SOURCE_LABELS[s]) for s in SOURCE_ORDER]
h.append(plt.Line2D([], [], marker="o", ls="", mfc="white", mec="black", label="failed QC"))
fig.legend(handles=h, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.1))
fig.savefig("genome_qc.png")

#!/usr/bin/env python3
"""Q2. How well does classical 7-locus MLST capture the genetic diversity revealed by cgMLST?

- within-ST cgMLST / core-SNP distances (diversity hidden inside an ST)
- discriminatory power (types, Simpson's D) of serovar, ST and cgMLST single-linkage thresholds
- partition concordance: adjusted Wallace ST <-> cgMLST thresholds
- cgMLST allele distance vs core-SNP distance; MLST tree vs core-SNP tree (normalised Robinson-Foulds)
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import adjusted_wallace, cophenetic, load, read_tree, robinson_foulds, simpson, single_linkage, upper
from plotstyle import CAT20, TEXT2, apply_style, panel_label

ap = argparse.ArgumentParser()
for k in ["summary", "cgmlst", "snp", "core_tree", "mlst_tree"]:
    ap.add_argument(f"--{k}", required=True)
ap.add_argument("--min_st_size", type=int, default=3)
a = ap.parse_args()

s, CG, SNP = load(a.summary, a.cgmlst, a.snp)
log = open("q2_summary.txt", "w")


def say(*x):
    print(*x)
    print(*x, file=log)


cgv, ii, jj = upper(CG)
snv = SNP.values[ii, jj]
st = s.ST.astype(str).values
known = ~np.isin(st, ["novel/incomplete", "nan"])
same_st = (st[ii] == st[jj]) & known[ii] & known[jj]

# ---- 1. diversity within STs
rows = []
for x, g in s[known].groupby("ST"):
    idx = g.index.values
    if len(idx) < 2:
        continue
    sub = CG.values[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)]
    subs = SNP.values[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)]
    rows.append({"ST": x, "serovar": g.serovar.mode().iat[0], "n": len(idx), "sources": g.source.nunique(),
                 "median_cgmlst": np.median(sub), "max_cgmlst": sub.max(), "median_snp": np.median(subs),
                 "max_snp": subs.max(), "cgmlst_clusters_10": single_linkage(CG.iloc[idx, idx], 10).nunique()})
within = pd.DataFrame(rows, columns=["ST", "serovar", "n", "sources", "median_cgmlst", "max_cgmlst", "median_snp",
                                     "max_snp", "cgmlst_clusters_10"]).sort_values("n", ascending=False)
within.to_csv("q2_within_st.tsv", sep="\t", index=False)
say(f"{s.ST.nunique()} STs among {len(s)} isolates ({(~known).sum()} novel/incomplete)")
say(within.head(15).to_string(index=False))
diff_st_close = ((~same_st) & known[ii] & known[jj] & (cgv <= 10)).sum()
say(f"\npairs with different ST but <= 10 cgMLST alleles apart: {diff_st_close}")
if len(within):
    say(f"max cgMLST distance within one ST: {within.max_cgmlst.max()} alleles "
        f"(ST{within.loc[within.max_cgmlst.idxmax(), 'ST']}); max core-SNP distance within one ST: {within.max_snp.max()}")

# ---- 2/3. discriminatory power + concordance across cgMLST thresholds
thresholds = [0, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000]
rows = []
for lev, labels in [("serovar", s.serovar), ("ST", s.ST)]:
    d, lo, hi = simpson(labels)
    rows.append({"partition": lev, "threshold": np.nan, "types": labels.nunique(), "simpson": d, "ci_low": lo,
                 "ci_high": hi, "AW_cg_to_ST": np.nan, "AW_ST_to_cg": np.nan})
for t in thresholds:
    cl = single_linkage(CG, t).values
    d, lo, hi = simpson(cl)
    rows.append({"partition": f"cgMLST<={t}", "threshold": t, "types": len(set(cl)), "simpson": d, "ci_low": lo,
                 "ci_high": hi, "AW_cg_to_ST": adjusted_wallace(cl, st), "AW_ST_to_cg": adjusted_wallace(st, cl),
                 "AW_cg_to_serovar": adjusted_wallace(cl, s.serovar), "AW_serovar_to_cg": adjusted_wallace(s.serovar, cl)})
disc = pd.DataFrame(rows)
disc.to_csv("q2_discrimination.tsv", sep="\t", index=False)
say("\n" + disc.round(3).to_string(index=False))

# ---- 4. distance concordance + tree topology
rho = spearmanr(cgv, snv).correlation
close = snv < 2000
slope = np.polyfit(cgv[close], snv[close], 1)[0] if close.sum() >= 3 else np.nan
core, mlst = read_tree(a.core_tree), read_tree(a.mlst_tree)
rf, n1, n2, ntaxa, shared = robinson_foulds(core, mlst)
ids = [i for i in s["sample"] if i in {t.name for t in mlst.get_terminals()}]
pos = s.reset_index().set_index("sample").loc[ids, "index"].values
C_core, C_mlst = cophenetic(core, ids), cophenetic(mlst, ids)
iu = np.triu_indices(len(ids), 1)
rho_tree = spearmanr(C_core[iu], C_mlst[iu]).correlation
say(f"\ncgMLST vs core-SNP pairwise distance: Spearman rho = {rho:.3f}; ~{slope:.2f} SNPs per allele difference (<2000 SNPs)")
say(f"normalised Robinson-Foulds core-SNP tree vs MLST tree: {rf:.3f} ({ntaxa} taxa; {n1} vs {n2} resolved splits; "
    f"{shared} shared = {shared / n1:.1%} of core-SNP splits recovered by MLST)")
say(f"patristic distance correlation core-SNP vs MLST tree: Spearman rho = {rho_tree:.3f}")
pd.DataFrame([{"spearman_cgmlst_vs_snp": rho, "snps_per_allele": slope, "rf_core_vs_mlst": rf,
               "splits_core": n1, "splits_mlst": n2, "shared_splits": shared, "taxa": ntaxa, "spearman_patristic": rho_tree}]).to_csv(
    "q2_tree_concordance.tsv", sep="\t", index=False)

# ---- figure
apply_style()
fig, axs = plt.subplots(1, 4, figsize=(20, 5.2), gridspec_kw={"wspace": 0.3, "width_ratios": [1.15, 1, 1, 1]})
ax = axs[0]
big = within[within.n >= a.min_st_size].sort_values("median_cgmlst", ascending=True)
for k, (_, r) in enumerate(big.iterrows()):
    idx = s.index[s.ST.astype(str) == r.ST].values
    sub = CG.values[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)]
    ax.scatter(sub + 0.5, np.full(len(sub), k) + np.random.default_rng(k).uniform(-0.25, 0.25, len(sub)),
               s=8, color=CAT20[k % len(CAT20)], alpha=0.7, lw=0)
    ax.plot([np.median(sub) + 0.5] * 2, [k - 0.35, k + 0.35], c="black", lw=1.4)
ax.set_xscale("log")
ax.axvline(10.5, ls="--", c="#999", lw=0.8)
ax.text(12, len(big) - 0.4, "outbreak-level\n(≤10 alleles)", ha="left", va="top", fontsize=7.5, color=TEXT2)
ax.set_yticks(range(len(big)), [f"ST{r.ST} {r.serovar[:14]} (n={r.n})" for _, r in big.iterrows()], fontsize=7.5)
ax.set_ylim(-0.6, max(len(big), 1) - 0.4)
if big.empty:
    ax.text(0.5, 0.5, f"no ST with ≥ {a.min_st_size} isolates", transform=ax.transAxes, ha="center", color=TEXT2)
ax.set(xlabel="Pairwise cgMLST allele differences (+0.5)", title="Diversity hidden inside one sequence type")
panel_label(ax, "a")

ax = axs[1]
cgd = disc[disc.partition.str.startswith("cgMLST")]
ax.plot(cgd.threshold + 1, cgd.types, "-o", c="#2171b5", ms=4, label="cgMLST cluster")
for lev, c in [("ST", "#E69F00"), ("serovar", "#009E73")]:
    v = disc.loc[disc.partition == lev, "types"].iat[0]
    ax.axhline(v, c=c, ls="--", lw=1.2, label=f"{lev} ({v} types)")
ax.axhline(len(s), c="#bbb", ls=":", lw=1)
ax.set_xscale("log")
ax.set_xticks(cgd.threshold + 1, cgd.threshold.astype(int), fontsize=7)
ax.set(xlabel="cgMLST single-linkage threshold (alleles)", ylabel="Number of types",
       title="Resolution: types per partition")
ax.legend(fontsize=7.5)
panel_label(ax, "b")

ax = axs[2]
ax.plot(cgd.threshold + 1, cgd.AW_cg_to_ST, "-o", c="#2171b5", ms=4, label="cgMLST → ST")
ax.plot(cgd.threshold + 1, cgd.AW_ST_to_cg, "-s", c="#E69F00", ms=4, label="ST → cgMLST")
ax.set_xscale("log")
ax.set_xticks(cgd.threshold + 1, cgd.threshold.astype(int), fontsize=7)
ax.set(xlabel="cgMLST single-linkage threshold (alleles)", ylabel="Adjusted Wallace coefficient", ylim=(-0.02, 1.05),
       title="Partition concordance")
ax.legend(fontsize=7.5, loc="center left")
panel_label(ax, "c")

ax = axs[3]
for mask, c, lab in [(~same_st, "#c7c7c7", "different ST"), (same_st, "#E69F00", "same ST")]:
    ax.scatter(cgv[mask] + 1, snv[mask] + 1, s=4, c=c, alpha=0.5, lw=0, label=lab, rasterized=True)
ax.set(xscale="log", yscale="log", xlabel="cgMLST allele differences (+1)", ylabel="Core-genome SNPs (+1)",
       title="cgMLST vs core-SNP distance")
ax.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}\nMLST tree recovers {shared / n1:.0%}\nof core-SNP tree splits", transform=ax.transAxes,
        va="top", fontsize=8)
ax.legend(fontsize=7.5, loc="lower right", markerscale=3)
panel_label(ax, "d")
fig.suptitle("Q2 · How much of the cgMLST-level diversity does 7-locus MLST capture?", x=0.08, ha="left",
             fontsize=13, fontweight="bold", y=1.04)
fig.savefig("q2_typing.png")

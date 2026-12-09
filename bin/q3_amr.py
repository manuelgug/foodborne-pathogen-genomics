#!/usr/bin/env python3
"""Q3. Are AMR profiles associated with particular clonal lineages?

- PERMANOVA (Jaccard distance between acquired-AMR profiles) explained by lineage (ST, serovar) vs source / country
- per-determinant enrichment in STs (Fisher exact, BH-FDR)
- phylogenetic clustering of each determinant: mean core-SNP distance among carriers vs random sets of equal size
  (clustered -> clonally inherited; dispersed -> horizontally spread across lineages)
- MDR prevalence by source
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.spatial.distance import pdist, squareform

from common import load
from plotstyle import CAT20, SOURCE_COLORS, SOURCE_LABELS, SOURCE_ORDER, TEXT2, apply_style, panel_label

ap = argparse.ArgumentParser()
ap.add_argument("--summary", required=True)
ap.add_argument("--amr", required=True)
ap.add_argument("--snp", required=True)
ap.add_argument("--perm", type=int, default=999)
ap.add_argument("--min_group", type=int, default=3)
ap.add_argument("--min_carriers", type=int, default=3)
ap.add_argument("--seed", type=int, default=42)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
log = open("q3_summary.txt", "w")


def say(*x):
    print(*x)
    print(*x, file=log)


s, SNP = load(a.summary, a.snp)
amr = pd.read_csv(a.amr, sep="\t")
amr = amr[~amr.intrinsic & amr["sample"].isin(s["sample"])]
X = pd.crosstab(amr["sample"], amr.element).reindex(s["sample"], fill_value=0).clip(upper=1)
cls = amr.drop_duplicates("element").set_index("element")["class"]
say(f"{len(s)} isolates, {X.shape[1]} acquired AMR determinants; {(X.sum(1) > 0).mean():.1%} carry >= 1; "
    f"MDR (>= 3 classes): {s.MDR.mean():.1%}")

# ---- PERMANOVA (one-way, pseudo-F; Anderson 2001)
Dj = squareform(pdist(X.values.astype(bool), "jaccard")) if X.shape[1] else np.zeros((len(s), len(s)))
Dj = np.nan_to_num(Dj)  # two empty profiles -> distance 0


def permanova(D, labels, n_perm):
    labels = np.asarray(labels)
    N, D2 = len(labels), D ** 2
    sst = D2[np.triu_indices(N, 1)].sum() / max(N, 1)

    def ssw(lab):
        tot = 0.0
        for g in np.unique(lab):
            idx = np.where(lab == g)[0]
            if len(idx) > 1:
                tot += D2[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)].sum() / len(idx)
        return tot
    k = len(np.unique(labels))
    w = ssw(labels)
    if k < 2 or N - k < 1 or w == 0 or sst == 0:
        return np.nan, np.nan, np.nan, k
    F = ((sst - w) / (k - 1)) / (w / (N - k))
    perm = np.array([ssw(rng.permutation(labels)) for _ in range(n_perm)])
    Fp = ((sst - perm) / (k - 1)) / (perm / (N - k))
    return (sst - w) / sst, F, (1 + (Fp >= F).sum()) / (n_perm + 1), k


# comparable subsets: groups with >= min_group isolates
rows = []
for fac in ["ST", "serovar", "source", "country"]:
    vc = s[fac].astype(str).value_counts()
    m = s[fac].astype(str).isin(vc[vc >= a.min_group].index).values
    r2, F, p, k = permanova(Dj[np.ix_(m, m)], s.loc[m, fac].astype(str).values, a.perm)
    rows.append({"factor": fac, "groups": k, "n": int(m.sum()), "R2": r2, "pseudo_F": F, "p": p})
perm = pd.DataFrame(rows)
perm.to_csv("q3_permanova.tsv", sep="\t", index=False)
say("\nPERMANOVA on Jaccard AMR-profile distances (groups with >= %d isolates):" % a.min_group)
say(perm.round(4).to_string(index=False))

# ---- per-determinant x ST enrichment
vc = s.ST.astype(str).value_counts()
sts = [x for x in vc[vc >= a.min_group].index if x != "novel/incomplete"]
common = [e for e in X.columns if X[e].sum() >= a.min_carriers]
rows = []
for e in common:
    for x in sts:
        inn = (s.ST.astype(str) == x).values
        t = [[X[e].values[inn].sum(), (~X[e].values[inn].astype(bool)).sum()],
             [X[e].values[~inn].sum(), (~X[e].values[~inn].astype(bool)).sum()]]
        o, p = fisher_exact(t, alternative="greater")
        rows.append({"element": e, "class": cls[e], "ST": x, "carriers_in_ST": t[0][0], "ST_n": inn.sum(),
                     "carriers_total": int(X[e].sum()), "odds_ratio": o, "p": p})
enr = pd.DataFrame(rows)
if len(enr):
    p = enr.p.values
    o = np.argsort(p)
    q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    enr["q_BH"] = np.minimum(q, 1)
    enr.sort_values("p").to_csv("q3_st_enrichment.tsv", sep="\t", index=False)
    sig = enr[enr.q_BH < 0.05]
    say(f"\n{len(sig)} determinant-ST associations at FDR < 5 %:")
    say(sig.sort_values("q_BH").head(25)[["element", "class", "ST", "carriers_in_ST", "ST_n", "carriers_total",
                                          "q_BH"]].to_string(index=False))

# ---- phylogenetic clustering of each determinant
S = SNP.values.astype(float)
rows = []
for e in common:
    idx = np.where(X[e].values == 1)[0]
    k = len(idx)
    obs = S[np.ix_(idx, idx)][np.triu_indices(k, 1)].mean()
    null = np.array([S[np.ix_(r, r)][np.triu_indices(k, 1)].mean()
                     for r in (rng.choice(len(s), k, replace=False) for _ in range(a.perm))])
    rows.append({"element": e, "class": cls[e], "carriers": k, "n_ST": s.ST.iloc[idx].nunique(),
                 "n_serovar": s.serovar.iloc[idx].nunique(), "n_sources": s.source.iloc[idx].nunique(),
                 "mean_snp_carriers": obs, "mean_snp_random": null.mean(), "dispersion": obs / null.mean(),
                 "p_clustered": (1 + (null <= obs).sum()) / (a.perm + 1)})
clu = pd.DataFrame(rows, columns=["element", "class", "carriers", "n_ST", "n_serovar", "n_sources",
                                  "mean_snp_carriers", "mean_snp_random", "dispersion", "p_clustered"]).sort_values("dispersion")
clu.to_csv("q3_determinant_clustering.tsv", sep="\t", index=False)
say("\nphylogenetic dispersion of determinants (carriers' mean SNP distance / random; < 1 = lineage-clustered):")
say(clu.round(3).to_string(index=False))

# MDR by source / ST
mdr_src = s.groupby("source").agg(n=("MDR", "size"), MDR=("MDR", "mean"), any_amr=("n_amr_determinants",
                                  lambda x: (x > 0).mean())).reindex([x for x in SOURCE_ORDER if x in set(s.source)])
mdr_src.to_csv("q3_mdr_by_source.tsv", sep="\t")
say("\n" + mdr_src.round(3).to_string())

# ---- figure
apply_style()
fig = plt.figure(figsize=(18, 8.5))
gs = fig.add_gridspec(2, 3, width_ratios=[2.1, 1, 1], hspace=0.55, wspace=0.35)

ax = fig.add_subplot(gs[:, 0])
order_el = clu.sort_values(["class", "carriers"], ascending=[True, False]).element.tolist()
st_lab = {x: s.loc[s.ST.astype(str) == x, "serovar"].mode().iat[0] for x in sts}
sts_sorted = sorted(sts, key=lambda x: (st_lab[x], -vc[x]))
H = np.array([[X.loc[(s.ST.astype(str) == x).values, e].mean() for e in order_el] for x in sts_sorted]).reshape(
    len(sts_sorted), len(order_el))
if H.size == 0:
    H = np.zeros((1, 1))
    ax.text(0, 0, "too few STs / determinants", ha="center", va="center", color=TEXT2)
im = ax.imshow(H, cmap="Reds", vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(len(order_el)), order_el, rotation=90, fontsize=7.5, style="italic")
ax.set_yticks(range(len(sts_sorted)), [f"ST{x}  {st_lab[x]}  (n={vc[x]})" for x in sts_sorted], fontsize=8)
classes = [cls[e] for e in order_el]
for i in range(1, len(classes)):
    if classes[i] != classes[i - 1]:
        ax.axvline(i - 0.5, c="white", lw=2)
start = 0
for i in range(1, len(classes) + 1):
    if i == len(classes) or classes[i] != classes[start]:
        ax.text((start + i - 1) / 2, -0.8, classes[start].replace("/", "/\n").lower(), ha="center", va="bottom",
                fontsize=6.5, rotation=90, color=TEXT2)
        start = i
ax.spines[:].set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01, shrink=0.45, anchor=(0, 0.0))
cb.set_label("Prevalence in ST")
ax.set_title(f"Acquired AMR determinants by sequence type (STs with ≥{a.min_group} isolates)", pad=95)
panel_label(ax, "a")

ax = fig.add_subplot(gs[0, 1])
pp = perm.set_index("factor").loc[["ST", "serovar", "source", "country"]]
cols = ["#E69F00", "#009E73", "#0072B2", "#999999"]
ax.bar(range(len(pp)), pp.R2, color=cols)
for i, (_, r) in enumerate(pp.iterrows()):
    ax.text(i, r.R2 + 0.01, f"p={r.p:.3f}\n{int(r.groups)} groups", ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(range(len(pp)), ["Sequence\ntype", "Serovar", "Isolation\nsource", "Country"])
ax.set(ylabel="PERMANOVA R² (AMR profile)", ylim=(0, np.nan_to_num(pp.R2.max()) * 1.35 + 0.05),
       title="What explains AMR-profile variation?")
panel_label(ax, "b")

ax = fig.add_subplot(gs[0, 2])
mf = s.assign(k=pd.cut(s.n_amr_classes, [-1, 0, 1, 2, 99], labels=["0", "1", "2", "≥3 (MDR)"]))
tab = pd.crosstab(mf.source, mf.k, normalize="index").reindex([x for x in SOURCE_ORDER if x in set(s.source)])
left = np.zeros(len(tab))
for c, col in zip(tab.columns, ["#f0f0f0", "#fcbba1", "#fb6a4a", "#a50f15"]):
    ax.barh(range(len(tab)), tab[c], left=left, color=col, label=c, edgecolor="white", lw=0.5)
    left += tab[c].values
ax.set_yticks(range(len(tab)), [SOURCE_LABELS[x] for x in tab.index])
ax.invert_yaxis()
ax.set(xlabel="Fraction of isolates", xlim=(0, 1), title="Resistance classes per isolate")
ax.legend(title="drug classes", fontsize=7.5, title_fontsize=7.5, ncol=4, bbox_to_anchor=(0.5, -0.22), loc="upper center")
panel_label(ax, "c")

ax = fig.add_subplot(gs[1, 1:])
c2 = clu.sort_values("dispersion")
ucls = sorted(c2["class"].unique())
cc = {k: CAT20[i % len(CAT20)] for i, k in enumerate(ucls)}
ax.bar(range(len(c2)), c2.dispersion, color=[cc[k] for k in c2["class"]])
for i, (_, r) in enumerate(c2.iterrows()):
    ax.text(i, r.dispersion + 0.02, f"{r.n_ST}", ha="center", va="bottom", fontsize=6.5, color=TEXT2)
ax.axhline(1, ls="--", c="#999", lw=0.8)
ax.set_ylim(0, max(1.05, c2.dispersion.max()) * 1.45)
ax.set_xticks(range(len(c2)), c2.element, rotation=90, fontsize=7.5, style="italic")
ax.set(ylabel="Carrier SNP distance / random", title="Clonal vs horizontally spread determinants "
       "(<1: carriers are phylogenetically clustered; number = STs carrying it)")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cc[k]) for k in ucls], labels=[k.lower() for k in ucls],
          fontsize=7, ncol=6, loc="upper left")
panel_label(ax, "d")
fig.suptitle("Q3 · Are AMR profiles associated with clonal lineages?", x=0.06, ha="left", fontsize=13,
             fontweight="bold", y=1.1)
fig.savefig("q3_amr.png")

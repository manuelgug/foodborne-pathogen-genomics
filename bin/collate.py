#!/usr/bin/env python3
"""Integrate per-isolate results into one table + distance matrices.

outputs: isolate_summary.tsv, amr_determinants.tsv, amrfinder_all.tsv, cgmlst_distances.tsv, snp_distances.tsv,
         typing_concordance.tsv (SISTR vs submitted serovar; this pipeline's AMRFinderPlus vs NCBI Pathogen Detection)
"""
import argparse
import os
import re

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
for k in ["isolates", "qc", "mlst", "sistr", "cgmlst", "snp"]:
    ap.add_argument(f"--{k}", required=True)
ap.add_argument("--amr", nargs="+", required=True)
ap.add_argument("--intrinsic_freq", type=float, default=0.95)
a = ap.parse_args()

iso = pd.read_csv(a.isolates, sep="\t", dtype=str)
iso["sample"] = iso.asm_acc.str.replace(".", "_", regex=False)
qc = pd.read_csv(a.qc, sep="\t")
keep = set(qc.loc[qc.qc_pass, "sample"])
df = iso[iso["sample"].isin(keep)].rename(columns={"serovar": "serovar_submitted"}).copy()
df = df.merge(qc[["sample", "contigs", "length", "N50", "completeness", "contamination", "ani_s_enterica"]],
              on="sample")

# ---- MLST
m = pd.read_csv(a.mlst, sep="\t", dtype=str)
m["sample"] = m.FILE.map(lambda p: os.path.basename(p).rsplit(".", 1)[0])
loci = [c for c in m.columns if c not in ("FILE", "SCHEME", "ST", "sample")]
m["ST"] = m.ST.where(m.ST.str.fullmatch(r"\d+"), "novel/incomplete")
m["mlst_profile"] = m[loci].agg("-".join, axis=1)
df = df.merge(m[["sample", "ST", "mlst_profile"]], on="sample", how="left")

# ---- SISTR
s = pd.read_csv(a.sistr, sep="\t", dtype=str)
s = s.rename(columns={"genome": "sample", "serovar": "serovar_sistr", "qc_status": "sistr_qc",
                      "cgmlst_ST": "sistr_cgmlst_ST", "serogroup": "serogroup"})
df = df.merge(s[["sample", "serovar_sistr", "serogroup", "sistr_qc", "sistr_cgmlst_ST"]], on="sample", how="left")
df["serovar"] = df.serovar_sistr.fillna("unknown")
# NCBI's own in-silico serotype (computed_types: serotype=X) is the comparator; submitted serovar as fallback
df["serovar_ncbi"] = df.computed_types.str.extract(r'serotype=(.*?),"*antigen_formula')[0].str.strip('"')
df["serovar_ncbi"] = df.serovar_ncbi.fillna(df.serovar_submitted)


def norm_serovar(x):
    x = str(x).lower()
    if "4,[5],12:i:-" in x:
        return "monophasic typhimurium"
    x = re.sub(r"salmonella|enterica|subsp\.?|serovar|ser\.|serotype|var\.", " ", x)
    return " ".join(x.split())


def serovar_match(ncbi, sistr):
    """Concordant if any NCBI alternative ('A or B') matches any SISTR alternative ('A|B');
    NaN when NCBI only reports an antigenic formula (no serovar name to compare)."""
    if pd.isna(ncbi) or pd.isna(sistr):
        return np.nan
    a = {norm_serovar(v) for v in re.split(r" or ", str(ncbi))}
    if all(":" in v and v != "monophasic typhimurium" for v in a):
        return np.nan
    return bool(a & {norm_serovar(v) for v in str(sistr).split("|")})


# ---- AMRFinderPlus (column names of v4 with v3 fallback)
tabs = [pd.read_csv(f, sep="\t", dtype=str) for f in a.amr if os.path.getsize(f) > 0]
amr = pd.concat(tabs, ignore_index=True)
amr = amr.rename(columns={"Name": "sample", "Gene symbol": "Element symbol", "Sequence name": "Element name",
                          "Element type": "Type", "Element subtype": "Subtype"})
amr.to_csv("amrfinder_all.tsv", sep="\t", index=False)
res = amr[(amr.Type == "AMR") & amr["sample"].isin(keep)].copy()
res = res.rename(columns={"Element symbol": "element", "Class": "class", "Subclass": "subclass",
                          "Subtype": "subtype", "Method": "method", "% Identity to reference": "identity"})
res = res[["sample", "element", "class", "subclass", "subtype", "method", "identity"]].drop_duplicates(["sample", "element"])
freq = res.groupby("element")["sample"].nunique() / len(keep)
intrinsic = set(freq[freq >= a.intrinsic_freq].index)
print("intrinsic (excluded, present in >= {:.0%} of genomes): {}".format(a.intrinsic_freq, sorted(intrinsic)))
res["intrinsic"] = res.element.isin(intrinsic)
res.to_csv("amr_determinants.tsv", sep="\t", index=False)
acq = res[~res.intrinsic]
g = acq.groupby("sample")
df = df.merge(g.element.agg(lambda x: ",".join(sorted(x))).rename("amr_determinants"), on="sample", how="left")
df = df.merge(g.element.size().rename("n_amr_determinants"), on="sample", how="left")
# drug classes for MDR (>= 3 classes); multi-class entries (e.g. AMINOGLYCOSIDE/QUINOLONE) count each class;
# EFFLUX (mdsAB pump) is not a drug class
cls = acq.assign(c=acq["class"].str.split("/")).explode("c")
cls = cls[cls.c != "EFFLUX"].groupby("sample").c
df = df.merge(cls.agg(lambda x: ",".join(sorted(set(x)))).rename("amr_classes"), on="sample", how="left")
df = df.merge(cls.nunique().rename("n_amr_classes"), on="sample", how="left")
df[["n_amr_determinants", "n_amr_classes"]] = df[["n_amr_determinants", "n_amr_classes"]].fillna(0).astype(int)
df["amr_determinants"] = df.amr_determinants.fillna("")
df["MDR"] = df.n_amr_classes >= 3

# ---- concordance with NCBI Pathogen Detection annotations
def pd_set(x):
    if pd.isna(x):
        return set()
    return {t.split("=")[0].strip() for t in str(x).split(",") if t.strip() and t.split("=")[0].strip() not in intrinsic}


rows = []
for _, r in df.iterrows():
    ours = set(filter(None, r.amr_determinants.split(",")))
    theirs = pd_set(r.AMR_genotypes)
    rows.append({"sample": r["sample"],
                 "serovar_ncbi": r.serovar_ncbi, "serovar_sistr": r.serovar_sistr,
                 "serovar_match": serovar_match(r.serovar_ncbi, r.serovar_sistr),
                 "amr_pd": ",".join(sorted(theirs)), "amr_this": ",".join(sorted(ours)),
                 "amr_identical": ours == theirs,
                 "amr_jaccard": len(ours & theirs) / len(ours | theirs) if ours | theirs else 1.0})
conc = pd.DataFrame(rows)
conc.to_csv("typing_concordance.tsv", sep="\t", index=False)
print(f"serovar SISTR vs NCBI (SeqSero2/submitted): {conc.serovar_match.mean():.1%} concordant (n={conc.serovar_match.notna().sum()})")
print(f"AMR profile identical to NCBI PD: {conc.amr_identical.mean():.1%}; mean Jaccard {conc.amr_jaccard.mean():.3f}")

# ---- cgMLST pairwise allele distances (missing loci ignored pairwise)
cg = pd.read_csv(a.cgmlst, sep="\t", dtype=str)
cg["FILE"] = cg.FILE.map(lambda p: os.path.basename(p).rsplit(".", 1)[0])
cg = cg[cg.FILE.isin(keep)].set_index("FILE")
P = cg.apply(lambda c: pd.to_numeric(c.str.replace("INF-", "", regex=False), errors="coerce")).fillna(0).astype(np.int64).values
called = P > 0
ids = list(cg.index)
D = np.zeros((len(ids), len(ids)), dtype=int)
for i in range(len(ids)):
    both = called[i] & called
    D[i] = ((P[i] != P) & both).sum(1)
pd.DataFrame(D, index=ids, columns=ids).to_csv("cgmlst_distances.tsv", sep="\t")
df = df.merge(pd.Series(called.mean(1), index=ids, name="cgmlst_called_frac"), left_on="sample",
              right_index=True, how="left")
print(f"cgMLST: {P.shape[1]} loci; median called fraction {np.median(called.mean(1)):.3f}")

# ---- core-SNP distances
snp = pd.read_csv(a.snp, sep="\t", index_col=0)
snp = snp.drop(index="Reference", columns="Reference", errors="ignore")
snp.to_csv("snp_distances.tsv", sep="\t")

df.to_csv("isolate_summary.tsv", sep="\t", index=False)
print(f"{len(df)} isolates in summary")

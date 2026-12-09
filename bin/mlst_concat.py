#!/usr/bin/env python3
"""Concatenate the 7 Achtman MLST allele sequences of every isolate with a complete, exact allele profile."""
import argparse
import glob
import os

import pandas as pd
from Bio import SeqIO

ap = argparse.ArgumentParser()
ap.add_argument("--mlst", required=True)
ap.add_argument("--scheme", required=True)
ap.add_argument("-o", "--out", required=True)
a = ap.parse_args()

m = pd.read_csv(a.mlst, sep="\t", dtype=str)
loci = [c for c in m.columns if c not in ("FILE", "SCHEME", "ST")]
alleles = {}
for f in glob.glob(os.path.join(a.scheme, "*.tfa")):
    for r in SeqIO.parse(f, "fasta"):
        alleles[r.id] = str(r.seq)
n = 0
with open(a.out, "w") as fh:
    for _, r in m.iterrows():
        ids = [f"{l}_{r[l]}" for l in loci]
        if not all(r[l].isdigit() and i in alleles for l, i in zip(loci, ids)):
            continue
        sample = os.path.basename(r.FILE).rsplit(".", 1)[0]
        fh.write(f">{sample}\n{''.join(alleles[i] for i in ids)}\n")
        n += 1
print(f"{n}/{len(m)} isolates with complete exact MLST profiles; loci: {','.join(loci)}")

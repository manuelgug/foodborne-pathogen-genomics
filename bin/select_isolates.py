#!/usr/bin/env python3
"""Stratified sample of Salmonella enterica isolates from the NCBI Pathogen Detection metadata table.

Each isolate is assigned to ONE source category (rules below); isolates matching several categories, or none,
are dropped. Then up to --per_source isolates per category are drawn with a fixed seed.

usage: select_isolates.py PDG*.amr.metadata.tsv --per_source 25 --years 2020-2024 --seed 42 -o isolates.tsv
"""
import argparse
import re

import numpy as np
import pandas as pd

COLS = ["target_acc", "asm_acc", "biosample_acc", "strain", "collection_date", "geo_loc_name", "epi_type",
        "host", "isolation_source", "IFSAC_category", "serovar", "computed_types", "asm_stats_n_contig",
        "asm_stats_length_bp", "AMR_genotypes", "bioproject_center", "scientific_name"]

HUMAN = re.compile(r"homo sapiens|^human", re.I)
HOSTS = {
    "poultry": re.compile(r"gallus|chicken|meleagris|turkey|broiler|layer hen", re.I),
    "cattle": re.compile(r"bos taurus|bovine|cattle|\bcow\b|calf|steer|heifer", re.I),
    "swine": re.compile(r"sus scrofa|porcine|swine|\bpig\b|hog", re.I),
}
IFSAC_MEAT = {
    "poultry": re.compile(r"^(chicken|turkey|poultry|other poultry|veterinary clinical/research\| (chicken|turkey|poultry))$"),
    "cattle": re.compile(r"^(beef|cow|veterinary clinical/research\| cow)$"),
    "swine": re.compile(r"^(pork|pig|veterinary clinical/research\| pig)$"),
}
# non-meat foods ("food products"): produce, nuts/seeds, spices, eggs, dairy, seafood, multi-ingredient
IFSAC_FOOD = re.compile(r"^(nuts|seeds|herbs|sprouts|eggs|dairy|fish|crustaceans|mollusks|multi-ingredient|"
                        r"tropical fruit|fruits|grains-beans|oils-sugars|other \(flavoring or seasoning\)|"
                        r"vegetable row crops.*|seeded vegetables.*|root/underground.*|fungi|pome fruit|"
                        r"stone fruit|melons|small fruit|sub-tropical fruit|nuts\| .*|spices.*)$")
IFSAC_ENV = re.compile(r"^environmental")


def classify(r):
    ifsac = str(r.IFSAC_category).strip().lower() if pd.notna(r.IFSAC_category) else ""
    host = str(r.host) if pd.notna(r.host) else ""
    hits = set()
    if r.epi_type == "clinical" and (HUMAN.search(host) or ifsac == "clinical/research| human"):
        hits.add("human_clinical")
    if r.epi_type != "clinical":
        for k in HOSTS:
            if IFSAC_MEAT[k].match(ifsac) or HOSTS[k].search(host):
                hits.add(k)
        if IFSAC_FOOD.match(ifsac) and not any(h.search(host) for h in HOSTS.values()):
            hits.add("food")
        if IFSAC_ENV.match(ifsac) and host.strip().lower() in {"", "not provided", "not collected", "missing",
                                                                "not applicable"}:
            hits.add("environmental")
    return hits.pop() if len(hits) == 1 else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("metadata")
    ap.add_argument("--per_source", type=int, default=25)
    ap.add_argument("--years", default="2020-2024")
    ap.add_argument("--max_contigs", type=int, default=300)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("-o", "--out", default="isolates.tsv")
    a = ap.parse_args()

    d = pd.read_csv(a.metadata, sep="\t", usecols=COLS, dtype=str, low_memory=False)
    d = d[d.asm_acc.str.startswith("GCA_", na=False) & d.scientific_name.eq("Salmonella enterica")]
    y0, y1 = map(int, a.years.split("-"))
    d["year"] = pd.to_numeric(d.collection_date.str[:4], errors="coerce")
    d = d[d.year.between(y0, y1)]
    d = d[pd.to_numeric(d.asm_stats_n_contig, errors="coerce") <= a.max_contigs]
    d = d[pd.to_numeric(d.asm_stats_length_bp, errors="coerce").between(4.3e6, 5.6e6)]
    d = d[d.geo_loc_name.notna() & ~d.geo_loc_name.str.lower().isin(["missing", "not provided", "not collected"])]
    d["source"] = d.apply(classify, axis=1)
    print("eligible isolates per source:\n" + d.source.value_counts(dropna=False).to_string())
    d = d[d.source.notna()]

    rng = np.random.default_rng(a.seed)
    picks = []
    for src, g in sorted(d.groupby("source")):
        g = g.sort_values("asm_acc")
        idx = rng.choice(len(g), size=min(a.per_source, len(g)), replace=False)
        picks.append(g.iloc[np.sort(idx)])
    out = pd.concat(picks)
    out["country"] = out.geo_loc_name.str.split(":").str[0].str.strip()
    out["sample"] = out.asm_acc
    keep = ["sample", "asm_acc", "target_acc", "biosample_acc", "strain", "source", "country", "geo_loc_name", "year",
            "collection_date", "host", "isolation_source", "IFSAC_category", "serovar", "computed_types",
            "AMR_genotypes", "bioproject_center"]
    out[keep].to_csv(a.out, sep="\t", index=False)
    print(f"selected {len(out)} isolates -> {a.out}")


if __name__ == "__main__":
    main()

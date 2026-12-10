#!/usr/bin/env python3
"""Workflow metro map -> docs/img/metro_map.{png,svg}. Stations mirror the processes in main.nf."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from metro import Metro  # noqa: E402

m = Metro({
    "amr":   ("#e8590c", "annotation & AMR"),
    "type":  ("#e0a800", "serovar & typing"),
    "meta":  ("#2470d8", "source metadata"),
    "core":  ("#0ca678", "core-SNP phylogeny"),
    "mlst":  ("#7048e8", "MLST phylogeny"),
})
YA, YT, YM, YC, YL = 0.0, 1.4, 2.8, 4.2, 5.6

m.input("in", 0.0, YM, "isolates.tsv", "150 isolates, 6 sources\nNCBI Pathogen Detection")
m.stop("qc", 2.8, YM, "Genome QC", "QUAST · CheckM2")
m.stop("sp", 5.2, YM, "Species ID", "fastANI ≥ 95 %", fan_pad=1.1)
m.stop("bakta", 9.6, YA, "Annotation", "Bakta")
m.stop("amrf", 12.4, YA, "AMR detection", "AMRFinderPlus + mutations")
m.stop("sistr", 9.6, YT, "Serovar", "SISTR")
m.stop("st", 12.4, YT, "7-locus MLST", "mlst (Achtman)")
m.stop("cg", 15.2, YT, "cgMLST", "chewBBACA, 3,165 loci")
m.stop("src", 12.4, YM, "Source metadata", "host · IFSAC · country · year")
m.stop("snippy", 9.6, YC, "Core SNPs", "Snippy vs LT2")
m.stop("corealn", 12.4, YC, "SNP alignment", "snippy-core · snp-dists")
m.stop("coretree", 15.2, YC, "Core-SNP tree", "IQ-TREE 3 · SH-aLRT")
m.stop("alleles", 9.6, YL, "MLST alleles", "7 loci concatenated")
m.stop("mlstaln", 12.4, YL, "Alignment", "MAFFT")
m.stop("mlsttree", 15.2, YL, "MLST tree", "IQ-TREE 3")
m.hub("col", 17.8, (YA, YL), "Integration", "one table per isolate")
m.output("q3", 19.8, YA, "Q3 · AMR × lineage", "PERMANOVA · Fisher", label="right", mono=False)
m.output("q2", 19.8, YT, "Q2 · MLST vs cgMLST", "Wallace · Simpson · RF", label="right", mono=False)
m.output("q1", 19.8, YM, "Q1 · Diversity by source", "rarefied richness · links", label="right", mono=False)
m.output("fig", 19.8, YC, "Annotated phylogeny", "tree + serovar + AMR", label="right", mono=False)

m.route("amr", ["in", "qc", "sp", "bakta", "amrf", "col", "q3"], YA)
m.route("type", ["in", "qc", "sp", "sistr", "st", "cg", "col", "q2"], YT)
m.route("meta", ["in", "qc", "sp", "src", "col", "q1"], YM)
m.route("core", ["in", "qc", "sp", "snippy", "corealn", "coretree", "col", "fig"], YC)
m.route("mlst", ["in", "qc", "sp", "alleles", "mlstaln", "mlsttree", "col"], YL)

m.phase(-1.6, 6.6, "1 · Genomes & QC")
m.phase(6.6, 16.8, "2 · Annotation, typing & phylogenetics")
m.phase(16.8, 24.2, "3 · Biological questions")

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "img")
os.makedirs(out, exist_ok=True)
m.render(os.path.join(out, "metro_map"))

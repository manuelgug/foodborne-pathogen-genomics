# foodborne-pathogen-genomics

[![CI](https://github.com/manuelgug/foodborne-pathogen-genomics/actions/workflows/ci.yml/badge.svg)](https://github.com/manuelgug/foodborne-pathogen-genomics/actions/workflows/ci.yml)
![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.04-23aa62)
![Containers](https://img.shields.io/badge/containers-BioContainers%20(pinned)-1d63ed)
![License](https://img.shields.io/badge/license-MIT-blue)

**Reproducible WGS characterisation of food-borne *Salmonella enterica*.** One Nextflow workflow takes public
genomes from [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/), runs genome QC, species
identification, annotation, serovar prediction, 7-locus MLST, cgMLST, core-SNP and MLST phylogenies and AMR
profiling. It then answers three biological questions about isolates from **human clinical cases, food, the
environment, poultry, cattle and swine**.

![workflow](docs/img/metro_map.png)

## Results at a glance

**150 isolates** (25 per source, 2020–2024, 14 countries) → **140 pass QC** → 53 serovars, 66 STs, 3,165-locus
cgMLST, 231,129-site core-SNP alignment, 74 acquired AMR determinants.

![phylogeny](results/phylogeny_figure/phylogeny_amr.png)

*Core-SNP phylogeny with isolation source, serovar, ST and every acquired AMR determinant (≥ 2 carriers),
coloured by drug class. Host-adapted clones (Dublin in cattle, monophasic Typhimurium ST34 in swine, Kentucky in
poultry) form tight clades, and MDR blocks follow clades rather than sources.*

### Q1 · How much genetic diversity exists among isolates from different sources?

![Q1](results/q1_sources/q1_sources.png)

* **Animal and clinical isolates are less diverse than expected by chance; food and environmental isolates are the
  most diverse.** Food carried 19 serovars in 22 isolates (Simpson's D 0.97) and environmental samples 17 in 25
  (0.96). Cattle (11 serovars, D 0.87), swine (11, 0.89) and human clinical (13, 0.90) had significantly lower
  within-source core-SNP distance than random label sets (permutation p = 0.026, 0.001, 0.005).
* **Animal reservoirs are host-structured.** 13–15 of 23–24 poultry, cattle and swine isolates have their closest
  genome in the same host species (Dublin → cattle, 4,[5],12:i:- → swine, Kentucky → poultry). The same is true for
  only 6/22 food and 7/25 environmental isolates.
* **Cross-source links exist even in a random sample.** 5 isolate pairs from different sources are ≤ 10 cgMLST
  alleles apart: *S.* Ouakam food ↔ poultry (3 pairs), Enteritidis food ↔ human, Newport environment ↔ human.
  This is the signal genomic source attribution is built on.

### Q2 · How well does 7-locus MLST capture cgMLST-level diversity?

![Q2](results/q2_typing/q2_typing.png)

* **An ST is a lineage, not an outbreak.** Isolates sharing an ST differ by up to 569 cgMLST alleles (ST19
  Typhimurium, median 434; ST11 Enteritidis median 262). Only ST1298 Alachua (identical) and ST1610 Ouakam (≤ 9)
  sit within outbreak range. At ≤ 10 alleles, cgMLST splits the 140 isolates into 127 clusters vs 66 STs.
* **The two typing systems nest; they don't conflict.** cgMLST clusters fall entirely within one ST up to 50
  alleles (adjusted Wallace cgMLST→ST = 1.00). Knowing the ST predicts the ≤ 10-allele cluster only 9 % better
  than chance (ST→cgMLST = 0.09). No two isolates with different STs are ≤ 10 alleles apart. The ST partition
  corresponds roughly to a 200–500-allele cgMLST threshold.
* **cgMLST tracks SNPs; the MLST tree does not track the genome tree.** cgMLST and core-SNP distances agree
  (Spearman ρ = 0.92, ~1.4 SNPs per allele within lineages). The MLST tree recovers only 30 % of the core-SNP
  tree's splits (normalised RF 0.64), so seven loci cannot resolve within- *or* between-lineage relationships
  reliably.

### Q3 · Are AMR profiles associated with particular clonal lineages?

![Q3](results/q3_amr/q3_amr.png)

* **Lineage explains AMR far better than source.** 50 % of isolates carry ≥ 1 acquired determinant and 27 % are
  MDR (≥ 3 classes). In PERMANOVA on AMR-profile distances, ST explains R² = 0.57 and serovar 0.55, against 0.08
  for isolation source and 0.10 for country (all p ≤ 0.002). MDR is highest in swine (48 %) and lowest in non-meat
  food (5 %). That difference is mostly *which clones* each source carries.
* **25 determinant–ST associations at FDR < 5 %.** Examples: *tet(B)* + *bla*<sub>TEM-1</sub> in monophasic ST34
  (7/7 MDR), *bla*<sub>CMY-2</sub> + *floR* + *sul2* in Dublin ST10, *gyrA* D87Y in Enteritidis ST11, and the
  *qnrA1*/*bla*<sub>CARB-2</sub>/*mph(A)* module in Newport ST132.
* **Two modes of AMR inheritance.** 8 of 32 recurrent determinants are confined to single lineages: chromosomal
  *fosA7* alleles, *gyrA* D87Y, and the ST132 module (carrier distance < 10 % of random). Typical plasmid genes are
  phylogenetically dispersed: *bla*<sub>CMY-2</sub> in 4 STs, *sul2* in 11, *tet(A)* in 17. Two US swine isolates
  (ST34, ST14) carry the colistin gene *mcr-9.1*.

### Validation & QC

| Check | Result |
|---|---|
| Genome QC ([figure](results/qc_filter/genome_qc.png)) | 140/150 pass; all 10 failures are CheckM2 contamination 5.2–10.5 % |
| Species ID | all QC-passed genomes 98.0–99.97 % ANI to *S. enterica* (LT2 or CT18) vs ~90 % to *S. bongori* |
| Serovar: SISTR vs NCBI's own *in-silico* serotype | 99.3 % concordant (n = 135 with a named NCBI serovar) |
| AMR: this pipeline vs NCBI Pathogen Detection | identical profile in 94.3 % of isolates (mean Jaccard 0.994); all differences are extra *mrx(A)* / *ramR* calls from the newer AMRFinderPlus database |

Key tables: [`isolate_summary.tsv`](results/collate/isolate_summary.tsv) (one row per isolate),
[`amr_determinants.tsv`](results/collate/amr_determinants.tsv),
[`typing_concordance.tsv`](results/collate/typing_concordance.tsv),
[`cgMLST.tsv`](results/chewbbaca/cgmlst/cgMLST.tsv), and `q*_summary.txt` plus statistics tables in
`results/q1_sources`, `results/q2_typing` and `results/q3_amr`.


## Quick start

```bash
git clone https://github.com/manuelgug/foodborne-pathogen-genomics && cd foodborne-pathogen-genomics

# full analysis (150 genomes; ~3 h on 16 CPUs; databases ~7 GB are downloaded once into ./databases)
docker build -t fpg-analysis:1.0.0 .            # analysis image (Python stats/figures + NCBI Datasets)
nextflow run main.nf -profile docker              # every tool runs in a pinned BioContainer
nextflow run main.nf -profile conda               # alternative: per-process conda environments

# 12-genome smoke test, no Bakta/CheckM2 databases (also run by GitHub Actions on every push)
nextflow run main.nf -profile test,docker

# redraw the workflow figure
python docs/make_metro_map.py
```

**Reproducibility.** The isolate set is frozen in [`assets/isolates.tsv`](assets/isolates.tsv), so re-running
reproduces these results. `--refresh_isolates` redraws it from the latest Pathogen Detection snapshot (same rules,
`--seed 42`). Every tool version is pinned (container tags / conda specs in
[`nextflow.config`](nextflow.config)). Every threshold is a parameter. IQ-TREE and all permutation tests are seeded.

## Isolate selection

[`bin/select_isolates.py`](bin/select_isolates.py) reads the Pathogen Detection metadata table
(`PDG000000002.4331`) and assigns each isolate to one source. It keeps isolates collected 2020–2024 that have a
GenBank assembly (≤ 300 contigs, 4.3–5.6 Mb) and a recorded location. It then draws 25 isolates per source with a
fixed seed:

| Source | Rule (`epi_type`, `host`, `IFSAC_category`) |
|---|---|
| Human clinical | clinical + *Homo sapiens* |
| Poultry / Cattle / Swine | non-clinical; host (e.g. *Gallus*, *Bos taurus*, *Sus scrofa*) **or** IFSAC meat/veterinary category (chicken/turkey, beef/cow, pork/pig) |
| Food (non-meat) | IFSAC produce, nuts/seeds, herbs/spices, eggs, dairy, seafood, multi-ingredient; no animal host |
| Environmental | IFSAC `environmental*` (water, production facility, …); no host |

Isolates that match more than one source, or none, are dropped.

## Method

| Step | What | Tools (pinned) |
|---|---|---|
| Genomes | Assemblies downloaded by accession | NCBI Datasets CLI 18 |
| QC | ≤ 300 contigs (≥ 500 bp), N50 ≥ 25 kb, 4.3–5.6 Mb, CheckM2 completeness ≥ 95 %, contamination ≤ 5 % | QUAST 5.3.0, CheckM2 1.1.0 |
| Species ID | fastANI ≥ 95 % to *S. enterica* (LT2, CT18), with *S. bongori*, *E. coli* and *C. koseri* as negative references | fastANI 1.34 |
| Annotation | CDS-focused annotation (light DB; ncRNA, CRISPR and sORF modules skipped) | Bakta 1.12.2 |
| AMR | Acquired genes + point mutations, combined protein + nucleotide mode on Bakta output, `--organism Salmonella --plus`. Determinants present in ≥ 95 % of genomes are treated as intrinsic. MDR = ≥ 3 drug classes | AMRFinderPlus 4.2.7 |
| Serovar | *In-silico* serotyping (antigen genes + cgMLST-330) | SISTR 1.1.3 |
| MLST | Achtman 7-locus scheme (`senterica_achtman_2`) | mlst 2.35.0 (PubMLST) |
| cgMLST | Study-specific wgMLST schema (bundled *Salmonella* Prodigal training file) → allele calling → paralog removal → loci called in ≥ 95 % of genomes. Pairwise distance = differing alleles among loci called in both genomes | chewBBACA 3.5.4 |
| Core SNPs | Contigs mapped to *S.* Typhimurium LT2 chromosome (NC_003197.2); core alignment; pairwise SNP distances | Snippy 4.6.0, snp-dists 0.8.2 |
| Phylogeny | Core-SNP ML tree (GTR+F+ASC+G4) and MLST tree from MAFFT-aligned concatenated alleles (ModelFinder); fast ML search, 1,000 SH-aLRT replicates, midpoint-rooted | IQ-TREE 3.1.4, MAFFT 7.525 |
| Statistics | Simpson's diversity (95 % CI), rarefied richness, permutation tests, adjusted Wallace, Robinson–Foulds, PERMANOVA, Fisher exact (BH-FDR) | Python (numpy/scipy/pandas) |

## Repository layout

```
main.nf, nextflow.config    workflow + all parameters, containers and profiles
modules/local/*.nf          processes: data, qc, annotation, typing, phylo, analysis
bin/*.py                    analysis scripts (Nextflow adds bin/ to PATH)
assets/                     frozen isolate sheet (150 + 12-genome test), reference genomes
results/                    curated outputs of the full run (tables + figures)
docs/                       metro map (and the script that draws it)
```

## Limitations

* **Sampling.** Public genomes reflect surveillance priorities: USA-heavy, with outbreak lineages over-represented.
  25 isolates per source is enough to compare diversity and AMR prevalence between sources. It is not enough for
  source attribution, and "food (non-meat)" pools very different commodities.
* **Conservative QC.** CheckM2 overestimates contamination in plasmid- and prophage-rich Enterobacterales
  isolates (median 3.4 % here). The MIMAG-style 5 % cutoff removed 10 genomes that are complete, single-species
  assemblies (`--max_contamination` to relax).
* **cgMLST schema.** The schema is built from the study genomes with chewBBACA. Distances are internally
  consistent but not nomenclature-compatible with EnteroBase cgMLST (3,002 loci) or PulseNet allele codes. Loading
  a public schema is a parameter change in `CHEWBBACA`.
* **Recombination is not masked** in the core-SNP alignment (no Gubbins/ClonalFrameML). Deep, inter-serovar branch
  lengths are inflated; within-lineage topology is robust.
* **Genotype ≠ phenotype.** AMR is predicted from genes/mutations. Phenotypic AST (available for some isolates in
  Pathogen Detection) would be needed to validate resistance calls, and plasmid context (e.g. MOB-suite) was not
  resolved.


## License

MIT

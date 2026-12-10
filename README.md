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
*How to read it: left to right, coloured lines are data streams and white stations are pipeline steps (tool or key setting underneath). Tall stations are where streams merge or split; grey and green boxes are input and output files.*

## The problem

Non-typhoidal *Salmonella enterica* is one of the leading causes of bacterial food-borne illness, and most human
infections trace back to animal reservoirs (poultry, cattle, swine) through food or the environment. A surveillance
laboratory needs three things from each isolate: a **type** that can link a human case to a food, animal or
environmental isolate (outbreak detection and source attribution), a **serovar** for reporting, and the **AMR
determinants** it carries. Whole-genome sequencing gives all three from one assay, and reference laboratories are
replacing PFGE and slide agglutination with genome-based typing and *in-silico* serotyping.

The resolution of the typing method decides what it can detect. The 7-locus Achtman MLST scheme assigns sequence
types (STs) that follow lineages and largely replace serotyping, but seven housekeeping loci cannot separate an
outbreak from unrelated isolates of the same lineage. cgMLST compares thousands of loci and resolves isolates a few
alleles apart, at the cost of schema management and nomenclature. The three questions below test this on a
source-balanced sample: **Q1** how diverse and how host-structured each source is, and whether close cross-source
links appear; **Q2** how much cgMLST-level diversity 7-locus MLST hides, i.e. whether an ST can stand in for an
outbreak cluster; **Q3** whether AMR follows clonal lineages or isolation sources, which decides whether resistance
surveillance should track clones or settings.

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

## R&D conclusion

Across 140 QC-passed genomes from six sources, 7-locus MLST and cgMLST are nested but differ widely in resolution.
MLST assigned 66 STs; cgMLST at ≤ 10 alleles split the same isolates into 127 clusters (Simpson's diversity 0.998
vs 0.978 for ST), and isolates sharing an ST were up to 569 alleles apart (ST19 Typhimurium; median 262 within ST11
Enteritidis). Every ≤ 10-allele cluster sat inside a single ST (adjusted Wallace 1.00), but the ST predicted the
cluster only 9 % better than chance (0.09). cgMLST distances tracked core-SNP distances (Spearman ρ = 0.92). Even in
this random sample, cgMLST flagged 5 cross-source pairs ≤ 10 alleles apart (Ouakam food–poultry, Enteritidis
food–human, Newport environment–human), the kind of link an ST match alone cannot separate from same-ST isolates
hundreds of alleles apart. For AMR, 50 % of isolates carried ≥ 1 acquired determinant and 27 % were MDR. ST explained
R² = 0.57 of AMR-profile variation against 0.08 for isolation source, with 25 determinant–ST associations at
FDR < 5 % and *mcr-9.1* in two swine isolates. Genotypic calls agreed with NCBI Pathogen Detection for 94.3 % of
isolates, and SISTR serovars with NCBI's for 99.3 %.

For routine use we recommend **cgMLST as the cluster-detection layer** (≤ 10 alleles as a screening threshold,
with core-SNP analysis of candidate clusters), with **ST and SISTR serovar reported as lineage context, not as
evidence of a link**. Before production, the study-specific schema should be replaced by a public,
nomenclature-stable one (e.g. EnteroBase), the CheckM2 contamination cutoff should be set on lab data (the 5 %
cutoff removed 10 complete single-species assemblies), and AMR genotypes should be reported as predictions until
concordance with phenotypic AST is shown. Because lineage explains AMR far better than source, resistance trends are
best summarised per ST/cgMLST cluster, not only per source.

## Validation plan

| Stage | What | Acceptance criterion (proposed) |
|---|---|---|
| 1 · Accuracy | ≥ 20 characterised reference strains (culture collection or proficiency-test isolates) with known serovar, ST and cgMLST profile, covering the main serovars here (Enteritidis, Typhimurium incl. monophasic 4,[5],12:i:-, Dublin, Kentucky, Newport, Infantis). Typed with the public cgMLST schema intended for routine use | ST and serovar 100 % concordant; ≥ 99 % allele-call concordance with the reference cgMLST profile |
| 2 · Repeatability / reproducibility | Same isolates re-extracted and re-sequenced in ≥ 3 runs, ≥ 2 operators (and 2 instruments if available); same reads re-run through the pipeline | ≤ 2 allele differences between replicate sequencings; identical ST, serovar and AMR profile; identical outputs on pipeline re-runs |
| 3 · Depth & quality limits | Reads from ≥ 5 high-depth isolates downsampled (e.g. 10–100×), assembled and typed. Needs a read-QC/assembly front end; this pipeline starts from assemblies | Minimum coverage = lowest depth with ≥ 95 % of cgMLST loci called and ≤ 2 allele differences from the full-depth profile; QC thresholds (contigs, N50, contamination) set from the same data |
| 4 · Serotyping | ≥ 100 routine isolates serotyped by slide agglutination (White–Kauffmann–Le Minor) and by SISTR | ≥ 95 % concordance; every discordance re-tested |
| 5 · AMR | The same isolates tested by broth microdilution MIC or disk diffusion, interpreted against EUCAST/CLSI breakpoints or ECOFFs | ≥ 95 % genotype–phenotype concordance per antimicrobial class; phenotypically resistant isolates without a determinant reviewed individually |
| 6 · Cluster threshold | Retrospective panel of epidemiologically confirmed outbreak isolates plus unrelated isolates of the same STs (different years/countries) | Chosen threshold (start ≤ 10 alleles) groups ≥ 95 % of confirmed outbreak isolates and separates ≥ 95 % of unrelated same-ST isolates |
| 7 · Feedback | Discordant isolates (serovar, AMR, cluster) re-sequenced or re-tested; confirmed cases added to a regression panel that is re-run after every tool or database update | No unexplained change on the regression panel; thresholds and databases updated with a documented reason |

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

## Software versions

Pinned in [`nextflow.config`](nextflow.config) (BioContainers tags and matching conda specs) and
[`envs/analysis.yml`](envs/analysis.yml) (analysis image built by the [`Dockerfile`](Dockerfile)): Nextflow ≥ 25.04,
QUAST 5.3.0, CheckM2 1.1.0, fastANI 1.34, Bakta 1.12.2, AMRFinderPlus 4.2.7, mlst 2.35.0, SISTR (sistr_cmd) 1.1.3,
chewBBACA 3.5.4, Snippy 4.6.0, snp-dists 0.8.2, MAFFT 7.525, IQ-TREE 3.1.4, NCBI Datasets CLI 18, Python 3.11,
pandas 2.2, numpy 1.26, scipy 1.14, scikit-learn 1.5, matplotlib 3.9, seaborn 0.13, Biopython 1.84.

Databases behind the results in this repository: AMRFinderPlus database 2026-10-29.1, Bakta light database v6.0
(2025-02-24), CheckM2 database (uniref100.KO.1), Pathogen Detection metadata `PDG000000002.4331`. Databases are
downloaded on the first run and cached in `./databases`, so a fresh clone gets the current releases; record their
versions with each run.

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

## References

* Achtman M. et al. (2012) Multilocus sequence typing as a replacement for serotyping in *Salmonella enterica*.
  *PLoS Pathog* 8:e1002776.
* Zhou Z. et al. (2020) The EnteroBase user's guide, with case studies on *Salmonella* transmissions, *Yersinia
  pestis* phylogeny, and *Escherichia* core genomic diversity. *Genome Res* 30:138–152.
* Di Tommaso P. et al. (2017) Nextflow enables reproducible computational workflows. *Nat Biotechnol* 35:316–319.
* Gurevich A. et al. (2013) QUAST: quality assessment tool for genome assemblies. *Bioinformatics* 29:1072–1075.
* Chklovski A. et al. (2023) CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality
  using machine learning. *Nat Methods* 20:1203–1212.
* Jain C. et al. (2018) High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries.
  *Nat Commun* 9:5114.
* Schwengers O. et al. (2021) Bakta: rapid and standardized annotation of bacterial genomes via alignment-free
  sequence identification. *Microb Genom* 7:000685.
* Feldgarden M. et al. (2021) AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic
  links among antimicrobial resistance, stress response, and virulence. *Sci Rep* 11:12728.
* Yoshida C.E. et al. (2016) The *Salmonella* In Silico Typing Resource (SISTR): an open web-accessible tool for
  rapidly typing and subtyping draft *Salmonella* genome assemblies. *PLoS One* 11:e0147101.
* Jolley K.A., Bray J.E., Maiden M.C.J. (2018) Open-access bacterial population genomics: BIGSdb software, the
  PubMLST.org website and their applications. *Wellcome Open Res* 3:124.
* Silva M. et al. (2018) chewBBACA: a complete suite for gene-by-gene schema creation and strain identification.
  *Microb Genom* 4:e000166.
* Katoh K., Standley D.M. (2013) MAFFT multiple sequence alignment software version 7: improvements in performance
  and usability. *Mol Biol Evol* 30:772–780.
* Minh B.Q. et al. (2020) IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era.
  *Mol Biol Evol* 37:1530–1534.
* Kalyaanamoorthy S. et al. (2017) ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat
  Methods* 14:587–589.
* Hunter P.R., Gaston M.A. (1988) Numerical index of the discriminatory ability of typing systems: an application
  of Simpson's index of diversity. *J Clin Microbiol* 26:2465–2466.
* Severiano A. et al. (2011) Adjusted Wallace coefficient as a measure of congruence between typing methods. *J Clin
  Microbiol* 49:3997–4000.
* Anderson M.J. (2001) A new method for non-parametric multivariate analysis of variance. *Austral Ecol* 26:32–46.
* Seemann T. mlst (https://github.com/tseemann/mlst), Snippy (https://github.com/tseemann/snippy), snp-dists
  (https://github.com/tseemann/snp-dists).

## License

MIT

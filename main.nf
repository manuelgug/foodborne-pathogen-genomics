#!/usr/bin/env nextflow
/*
 * foodborne-pathogen-genomics
 * Public Salmonella enterica genomes (NCBI Pathogen Detection) -> QC -> species ID -> annotation ->
 * serovar / MLST / cgMLST -> core-SNP + MLST phylogenies -> AMR -> source, typing-resolution and AMR-lineage analyses
 */

include { SELECT_ISOLATES; DOWNLOAD_GENOMES; DOWNLOAD_REFERENCES } from './modules/local/data'
include { QUAST; CHECKM2_DB; CHECKM2; FASTANI; QC_FILTER }          from './modules/local/qc'
include { BAKTA_DB; BAKTA; AMRFINDER_DB; AMRFINDER }                from './modules/local/annotation'
include { MLST; MLST_SCHEME; MLST_CONCAT; MAFFT; SISTR; CHEWBBACA } from './modules/local/typing'
include { SNIPPY; SNIPPY_CORE; SNP_DISTS; IQTREE as IQTREE_CORE; IQTREE as IQTREE_MLST } from './modules/local/phylo'
include { COLLATE; Q1_SOURCES; Q2_TYPING; Q3_AMR; PHYLOGENY_FIGURE } from './modules/local/analysis'

workflow {
    main:
    no_file = file("${projectDir}/assets/NO_FILE")
    no_file2 = file("${projectDir}/assets/NO_FILE2")

    // 1. Isolates: frozen sample sheet (default) or a fresh stratified draw from NCBI Pathogen Detection
    isolates = params.refresh_isolates ? SELECT_ISOLATES().isolates : channel.value(file(params.isolates))
    chunks = isolates.splitCsv(header: true, sep: '\t').map { r -> r.asm_acc }.collate(params.download_chunk)
    genomes = DOWNLOAD_GENOMES(chunks).fna.flatten().map { f -> [f.baseName, f] }
    refs = DOWNLOAD_REFERENCES(file(params.references))

    // 2. Genome QC + species identification
    all_fna = genomes.map { it[1] }.collect()
    quast = QUAST(all_fna)
    checkm2 = params.skip_checkm2 ? channel.value(no_file) : CHECKM2(all_fna, CHECKM2_DB()).report
    ani = FASTANI(all_fna, refs.ani_refs)
    qc = QC_FILTER(isolates, quast.report, checkm2, ani.tsv, file(params.references))
    pass_ids = qc.pass.splitText().map { it.trim() }.filter { it }.map { [it, true] }
    good = genomes.join(pass_ids).map { id, f, _ok -> [id, f] }
    good_fna = good.map { it[1] }.collect()

    // 3. Annotation + AMR (AMRFinderPlus combined protein+nucleotide mode on Bakta output)
    if (params.skip_bakta) {
        amr_in = good.map { id, f -> [id, f, no_file, no_file2] }
    } else {
        amr_in = BAKTA(good, BAKTA_DB()).annotation
    }
    amr = AMRFINDER(amr_in, AMRFINDER_DB()).report.collect()

    // 4. Typing: serovar (SISTR), 7-locus MLST, cgMLST (chewBBACA)
    mlst = MLST(good_fna)
    sistr = SISTR(good_fna)
    cg = CHEWBBACA(good_fna)
    mlst_aln = MAFFT(MLST_CONCAT(mlst.tsv, MLST_SCHEME()).fasta)
    mlst_tree = IQTREE_MLST(mlst_aln.map { ['mlst', it, 'MFP'] })

    // 5. Core-genome SNP phylogeny (Snippy contigs mode vs S. Typhimurium LT2)
    snps = SNIPPY(good, refs.snippy_ref)
    core = SNIPPY_CORE(snps.collect(), refs.snippy_ref)
    dists = SNP_DISTS(core.aln)
    core_tree = IQTREE_CORE(core.aln.map { ['core_snp', it, params.iqtree_model] })

    // 6. Integration + the three biological questions
    col = COLLATE(isolates, qc.qc, mlst.tsv, sistr.tsv, amr, cg.profiles, dists.tsv)
    Q1_SOURCES(col.summary, col.cgmlst_dist, col.snp_dist)
    Q2_TYPING(col.summary, col.cgmlst_dist, col.snp_dist, core_tree.tree, mlst_tree.tree)
    Q3_AMR(col.summary, col.amr, col.snp_dist)
    PHYLOGENY_FIGURE(col.summary, col.amr, core_tree.tree)
}

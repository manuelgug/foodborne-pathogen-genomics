process COLLATE {
    // one table per isolate: metadata + QC + serovar + ST + AMR; cgMLST/SNP distance matrices
    input:
    path isolates
    path qc
    path mlst
    path sistr
    path amr
    path cgmlst
    path snp

    output:
    path 'isolate_summary.tsv', emit: summary
    path 'amr_determinants.tsv', emit: amr
    path 'amrfinder_all.tsv'
    path 'cgmlst_distances.tsv', emit: cgmlst_dist
    path 'snp_distances.tsv', emit: snp_dist
    path 'typing_concordance.tsv'

    script:
    """
    collate.py --isolates ${isolates} --qc ${qc} --mlst ${mlst} --sistr ${sistr} --amr ${amr} \\
        --cgmlst ${cgmlst} --snp ${snp}
    """
}

process Q1_SOURCES {
    input:
    path summary
    path cgmlst_dist
    path snp_dist

    output:
    path 'q1_*'

    script:
    """
    q1_sources.py --summary ${summary} --cgmlst ${cgmlst_dist} --snp ${snp_dist} --seed ${params.seed}
    """
}

process Q2_TYPING {
    input:
    path summary
    path cgmlst_dist
    path snp_dist
    path core_tree
    path mlst_tree

    output:
    path 'q2_*'

    script:
    """
    q2_typing.py --summary ${summary} --cgmlst ${cgmlst_dist} --snp ${snp_dist} --core_tree ${core_tree} \\
        --mlst_tree ${mlst_tree}
    """
}

process Q3_AMR {
    input:
    path summary
    path amr
    path snp_dist

    output:
    path 'q3_*'

    script:
    """
    q3_amr.py --summary ${summary} --amr ${amr} --snp ${snp_dist} --perm ${params.n_permutations} \\
        --seed ${params.seed}
    """
}

process PHYLOGENY_FIGURE {
    input:
    path summary
    path amr
    path tree

    output:
    path 'phylogeny_*'

    script:
    """
    phylogeny_figure.py --summary ${summary} --amr ${amr} --tree ${tree}
    """
}

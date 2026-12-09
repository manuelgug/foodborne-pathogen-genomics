process MLST {
    input:
    path fna

    output:
    path 'mlst.tsv', emit: tsv

    script:
    """
    mlst --scheme ${params.mlst_scheme} --legacy --threads ${task.cpus} ${fna} > mlst.tsv
    """
}

process MLST_SCHEME {
    // export the pinned PubMLST allele files bundled with the mlst container
    output:
    path 'scheme'

    script:
    """
    d=\$(find -L \$(dirname \$(which mlst))/.. -maxdepth 5 -type d -name ${params.mlst_scheme} | head -1)
    cp -rL \$d scheme
    """
}

process MLST_CONCAT {
    input:
    path mlst
    path scheme

    output:
    path 'mlst_concat.fna', emit: fasta

    script:
    """
    mlst_concat.py --mlst ${mlst} --scheme ${scheme} -o mlst_concat.fna
    """
}

process MAFFT {
    input:
    path fasta

    output:
    path 'mlst_concat.aln'

    script:
    """
    mafft --auto --thread ${task.cpus} ${fasta} > mlst_concat.aln
    """
}

process SISTR {
    input:
    path fna

    output:
    path 'sistr.tsv', emit: tsv

    script:
    """
    args=""
    for f in ${fna}; do args="\$args -i \$f \${f%.fna}"; done
    sistr --qc -f tab -o sistr -t ${task.cpus} \$args
    sed -E 's#[^\\t]*/([^/\\t]+\\.fna)#\\1#g' sistr.tab > sistr.tsv   # drop host-specific work-dir paths
    """
}

process CHEWBBACA {
    // study-specific wgMLST schema -> allele calling -> paralog removal -> cgMLST loci (>= threshold of genomes)
    input:
    path fna

    output:
    path 'cgmlst/cgMLST.tsv', emit: profiles
    path 'cgmlst/*'
    path 'allelecall/results_statistics.tsv'
    path 'allelecall/loci_summary_stats.tsv'

    script:
    def t = params.cgmlst_threshold
    """
    mkdir genomes && for f in ${fna}; do ln -s ../\$f genomes/\$f; done
    ptf=\$(python -c "import CHEWBBACA,os;print(os.path.dirname(CHEWBBACA.__file__))")/prodigal_training_files/Salmonella_enterica.trn
    chewBBACA.py CreateSchema -i genomes -o schema --n Senterica --ptf \$ptf --cpu ${task.cpus}
    chewBBACA.py AlleleCall -i genomes -g schema/Senterica -o allelecall --cpu ${task.cpus}
    chewBBACA.py RemoveGenes -i allelecall/results_alleles.tsv -g allelecall/paralogous_counts.tsv \\
        -o allelecall/results_alleles_NoParalogs.tsv
    chewBBACA.py ExtractCgMLST -i allelecall/results_alleles_NoParalogs.tsv -o cgmlst --t ${t}
    cp cgmlst/cgMLST${(t * 100) as int}.tsv cgmlst/cgMLST.tsv
    """
}

process QUAST {
    input:
    path fna

    output:
    path 'quast/transposed_report.tsv', emit: report

    script:
    """
    quast.py ${fna} -o quast --threads ${task.cpus} --no-plots --no-html --no-icarus --min-contig 500
    """
}

process CHECKM2_DB {
    storeDir "${params.db_dir}"

    output:
    path 'checkm2_db'

    script:
    """
    checkm2 database --download --path checkm2_db --no_write_json_db
    """
}

process CHECKM2 {
    input:
    path fna
    path db

    output:
    path 'quality_report.tsv', emit: report

    script:
    """
    checkm2 predict -i ${fna} -x fna -o out -t ${task.cpus} --remove_intermediates \\
        --database_path \$(find -L ${db} -name '*.dmnd' | head -1)
    mv out/quality_report.tsv .
    """
}

process FASTANI {
    input:
    path fna
    path refs

    output:
    path 'fastani.tsv', emit: tsv

    script:
    """
    ls ${fna} > q.txt
    ls ${refs} > r.txt
    fastANI --ql q.txt --rl r.txt -o fastani.tsv -t ${task.cpus}
    """
}

process QC_FILTER {
    input:
    path isolates
    path quast
    path checkm2
    path fastani
    path refs

    output:
    path 'genome_qc.tsv', emit: qc
    path 'pass.txt', emit: pass
    path 'genome_qc.png'

    script:
    """
    genome_qc.py --isolates ${isolates} --quast ${quast} --checkm2 ${checkm2} --fastani ${fastani} --refs ${refs} \\
        --min_completeness ${params.min_completeness} --max_contamination ${params.max_contamination} \\
        --max_contigs ${params.max_contigs} --min_n50 ${params.min_n50} --genome_size ${params.genome_size} \\
        --min_ani ${params.min_ani}
    """
}

process SNIPPY {
    tag "${id}"

    input:
    tuple val(id), path(fna)
    path ref

    output:
    path "${id}"

    script:
    """
    snippy --ctgs ${fna} --ref ${ref} --outdir ${id} --prefix snps --cpus ${task.cpus} --force --quiet
    rm -f ${id}/snps.bam ${id}/snps.bam.bai ${id}/snps.raw.vcf
    """
}

process SNIPPY_CORE {
    input:
    path dirs
    path ref

    output:
    path 'core.aln', emit: aln
    path 'core.txt'
    path 'core.tab'

    script:
    """
    snippy-core --ref ${ref} --prefix core ${dirs}
    """
}

process SNP_DISTS {
    input:
    path aln

    output:
    path 'snp_dists.tsv', emit: tsv

    script:
    """
    snp-dists -j ${task.cpus} -b ${aln} > snp_dists.tsv
    """
}

process IQTREE {
    tag "${name}"

    input:
    tuple val(name), path(aln), val(model)

    output:
    path "${name}.treefile", emit: tree
    path "${name}.iqtree"
    path "${name}.log"

    script:
    """
    iqtree3 -s ${aln} -m ${model} ${params.iqtree_args} -T ${task.cpus} --seed ${params.seed} --prefix ${name} -redo
    """
}

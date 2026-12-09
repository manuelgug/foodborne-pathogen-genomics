process BAKTA_DB {
    storeDir "${params.db_dir}"

    output:
    path 'bakta_db'

    script:
    """
    bakta_db download --output bakta_db --type ${params.bakta_db_type}
    """
}

process BAKTA {
    tag "${id}"

    input:
    tuple val(id), path(fna)
    path db

    output:
    tuple val(id), path("${id}.bakta.fna"), path("${id}.bakta.faa"), path("${id}.bakta.gff3"), emit: annotation
    path "${id}.bakta.tsv"
    path "${id}.bakta.txt"

    script:
    """
    bakta ${fna} --db \$(dirname \$(find -L ${db} -name version.json | head -1)) --prefix ${id}.bakta --output out \\
        --genus Salmonella --species enterica \\
        --threads ${task.cpus} ${params.bakta_args} --force
    mv out/${id}.bakta.{fna,faa,gff3,tsv,txt} .
    """
}

process AMRFINDER_DB {
    storeDir "${params.db_dir}"

    output:
    path 'amrfinder_db'

    script:
    """
    amrfinder_update -d amrfinder_db
    """
}

process AMRFINDER {
    tag "${id}"

    input:
    tuple val(id), path(fna), path(faa), path(gff)
    path db

    output:
    path "${id}.amrfinder.tsv", emit: report

    script:
    // combined protein + nucleotide mode on Bakta output; nucleotide-only when annotation is skipped
    def mode = faa.name.startsWith('NO_FILE') ? "-n ${fna}" : "-n ${fna} -p ${faa} -g ${gff} -a bakta"
    """
    amrfinder ${mode} --organism Salmonella --plus --name ${id} -d ${db}/latest \\
        --threads ${task.cpus} -o ${id}.amrfinder.tsv
    """
}

process SELECT_ISOLATES {
    // Stratified, seeded draw from the latest NCBI Pathogen Detection Salmonella metadata (~850 MB download)
    output:
    path 'isolates.tsv', emit: isolates
    path 'selection.log'

    script:
    """
    f=\$(curl -s ${params.pd_metadata_url} | grep -o 'PDG[0-9.]*amr.metadata.tsv' | head -1)
    curl -s -o metadata.tsv ${params.pd_metadata_url}\$f
    echo "source: ${params.pd_metadata_url}\$f" > selection.log
    select_isolates.py metadata.tsv --per_source ${params.per_source} --years ${params.years} \\
        --max_contigs ${params.max_contigs} --seed ${params.seed} -o isolates.tsv >> selection.log
    rm metadata.tsv
    """
}

process DOWNLOAD_GENOMES {
    tag "${acc.size()} genomes"
    maxForks 3
    errorStrategy 'retry'
    maxRetries 3

    input:
    val acc

    output:
    path '*.fna', emit: fna

    script:
    """
    printf '%s\\n' ${acc.join(' ')} > acc.txt
    datasets download genome accession --inputfile acc.txt --include genome --filename g.zip --no-progressbar
    unzip -q g.zip
    for f in ncbi_dataset/data/GC*/*_genomic.fna; do
        a=\$(basename \$(dirname \$f))
        mv \$f \${a//./_}.fna
    done
    rm -rf ncbi_dataset g.zip
    """
}

process DOWNLOAD_REFERENCES {
    // fastANI reference panel + chromosome-only Snippy reference
    input:
    path refs

    output:
    path 'ani_refs/*.fna', emit: ani_refs
    path 'snippy_ref.fna', emit: snippy_ref

    script:
    """
    cut -f1 ${refs} | tail -n +2 > acc.txt
    datasets download genome accession --inputfile acc.txt --include genome --filename r.zip --no-progressbar
    unzip -q r.zip
    mkdir ani_refs
    for f in ncbi_dataset/data/GC*/*_genomic.fna; do
        a=\$(basename \$(dirname \$f)); mv \$f ani_refs/\${a//./_}.fna
    done
    ref=${params.snippy_reference}
    python - <<EOF
from Bio import SeqIO
rec = next(SeqIO.parse("ani_refs/\${ref//./_}.fna", "fasta"))   # first record = chromosome
SeqIO.write(rec, "snippy_ref.fna", "fasta")
EOF
    rm -rf ncbi_dataset r.zip
    """
}

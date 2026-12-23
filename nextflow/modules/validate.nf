process VALIDATE {
    publishDir "${params.outdir}/blast_validation", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 1

    input:
    tuple val(accession), path(gbk)
    path script

    output:
    path "gene_validation_results.csv"

    script:
    """
    python -u ${script} ${accession} ${gbk} ./gene_validation_results.csv
    """
}

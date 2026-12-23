process FASTQC {
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(accession), path(r1), path(r2)

    output:
    path "*_fastqc.{html,zip}"

    script:
    """
    fastqc ${r1} ${r2} --outdir .
    """
}

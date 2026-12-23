process CUTADAPT {
    publishDir "${params.outdir}/logs", mode: 'copy', pattern: '*.log'

    input:
    tuple val(accession), path(r1), path(r2)

    output:
    tuple val(accession), path("${accession}_1.trimmed.fastq"), path("${accession}_2.trimmed.fastq"), emit: reads
    path "${accession}_cutadapt.log"

    script:
    """
    cutadapt \\
      -a AGATCGGAAGAGC \\
      -A AGATCGGAAGAGC \\
      -q 20,20 \\
      --minimum-length 50 \\
      -o ${accession}_1.trimmed.fastq \\
      -p ${accession}_2.trimmed.fastq \\
      ${r1} ${r2} \\
      > ${accession}_cutadapt.log
    """
}

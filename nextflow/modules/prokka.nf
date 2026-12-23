process PROKKA {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(accession), path(contigs)

    output:
    tuple val(accession), path("prokka/${accession}.gbk"), emit: gbk
    path "prokka"

    script:
    """
    prokka \\
      --outdir prokka \\
      --prefix ${accession} \\
      --genus Escherichia \\
      --species coli \\
      --cpus ${task.cpus} \\
      --centre XXX \\
      --compliant \\
      --force \\
      ${contigs}
    """
}

process QUAST {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(accession), path(contigs)

    output:
    path "quast"

    script:
    """
    quast.py ${contigs} -o quast --threads ${task.cpus}
    """
}

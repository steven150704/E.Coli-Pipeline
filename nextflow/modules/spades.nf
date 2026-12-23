process SPADES {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(accession), path(r1), path(r2)

    output:
    tuple val(accession), path("assembly/contigs.fasta"), emit: contigs
    path "assembly/spades.log"

    script:
    """
    spades.py -1 ${r1} -2 ${r2} -o assembly --threads ${task.cpus} --isolate
    """
}

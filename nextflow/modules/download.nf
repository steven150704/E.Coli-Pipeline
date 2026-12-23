process DOWNLOAD {
    input:
    val accession

    output:
    tuple val(accession), path("${accession}_1.fastq"), path("${accession}_2.fastq"), emit: reads

    script:
    if (params.max_spots)
        """
        fastq-dump ${accession} -X ${params.max_spots} --split-files -O .
        """
    else
        """
        fasterq-dump ${accession} -O . --split-files --threads ${task.cpus}
        """
}

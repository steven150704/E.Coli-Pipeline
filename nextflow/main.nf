include { DOWNLOAD }                 from './modules/download'
include { FASTQC as FASTQC_RAW }     from './modules/fastqc'
include { CUTADAPT }                 from './modules/cutadapt'
include { FASTQC as FASTQC_TRIMMED } from './modules/fastqc'
include { SPADES }                   from './modules/spades'
include { QUAST }                    from './modules/quast'
include { PROKKA }                   from './modules/prokka'
include { VALIDATE }                 from './modules/validate'

workflow {
    DOWNLOAD(params.accession)
    FASTQC_RAW(DOWNLOAD.out.reads)
    CUTADAPT(DOWNLOAD.out.reads)
    FASTQC_TRIMMED(CUTADAPT.out.reads)
    SPADES(CUTADAPT.out.reads)
    QUAST(SPADES.out.contigs)
    PROKKA(SPADES.out.contigs)
    VALIDATE(PROKKA.out.gbk, file("${projectDir}/../scripts/gene_validation.py"))
}

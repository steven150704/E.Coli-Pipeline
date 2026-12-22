#!/usr/bin/env bash
set -euo pipefail



if [ $# -lt 1 ]; then #check if the user provided an argument, if not then if is true
  echo "Usage: $0 <SRA_ACCESSION>" #print onto the screen
  exit 1 #stop the script with an error code
fi # close the if statement 


ACCESSION="$1" #get the first argument from the command line and assign it to the variable ACCESSION
THREADS=8 #how many threads to use for multithreaded tools 


# folder paths for the pipeline
RAW_DIR="data/raw"
TRIM_DIR="data/trimmed"
QC_DIR="results/bash/fastqc"
ASSEMBLY_DIR="results/bash/assembly"
QUAST_DIR="results/bash/quast"
PROKKA_DIR="results/bash/prokka"


# create output directories 
mkdir -p "$RAW_DIR" "$TRIM_DIR" "$QC_DIR" "$ASSEMBLY_DIR" "$QUAST_DIR" "$PROKKA_DIR"


#connect to NCBI servers and downloads sequencing data for given accession number 
echo "Downloading $ACCESSION from SRA" 
#save to RAW_DIR, split paired end reads into seperate files, use multiple threads for download  
fasterq-dump "$ACCESSION" -O "$RAW_DIR" --split-files --threads "$THREADS" 


# define paths to raw read files
R1="$RAW_DIR/${ACCESSION}_1.fastq" # assigns the path to the first read file (forward read)
R2="$RAW_DIR/${ACCESSION}_2.fastq" # assigns the path to the second read file (reverse read)


# assess the quality of raw reads using FastQC
echo "Running FastQC on raw reads"
fastqc "$R1" "$R2" --outdir "$QC_DIR" # run FastQC on the raw reads and save the output to the QC_DIR


# trim bases with score below 20, discard reads shorter than 50 bases after trimming
echo "Trimming reads with Cutadapt"
# save the trimmed reads to the TRIM_DIR and log the trimming process to a log file
cutadapt \
  -a AGATCGGAAGAGC \
  -A AGATCGGAAGAGC \
  -q 20,20 \
  --minimum-length 50 \
  -o "$TRIM_DIR/${ACCESSION}_1.trimmed.fastq" \
  -p "$TRIM_DIR/${ACCESSION}_2.trimmed.fastq" \
  "$R1" "$R2" \
  > "$TRIM_DIR/${ACCESSION}_cutadapt.log"


# run FastQC on the trimmed reads
echo "Running FastQC on trimmed reads"
fastqc \
  "$TRIM_DIR/${ACCESSION}_1.trimmed.fastq" \
  "$TRIM_DIR/${ACCESSION}_2.trimmed.fastq" \
  --outdir "$QC_DIR"


# run SPAdes to assemble sequences from trimmed reads and save output to ASSEMBLY_DIR
echo  "Assembling genome with SPAdes"
spades.py \
  -1 "$TRIM_DIR/${ACCESSION}_1.trimmed.fastq" \
  -2 "$TRIM_DIR/${ACCESSION}_2.trimmed.fastq" \
  -o "$ASSEMBLY_DIR" \
  --threads "$THREADS" \
  --isolate # treat the sample as an isolate genome


ASSEMBLY_FASTA="$ASSEMBLY_DIR/contigs.fasta" # path to the assembled genome in FASTA format


#evaluate assembly quality using QUAST and save output to QUAST_DIR
echo "Evaluating assembly with QUAST"
quast.py "$ASSEMBLY_FASTA" -o "$QUAST_DIR" --threads "$THREADS"


#annotate the assembled genome using Prokka, tell it the genus and species, and save output to PROKKA_DIR
echo "Annotating genome with Prokka"
prokka \
  --outdir "$PROKKA_DIR" \
  --prefix "$ACCESSION" \
  --genus Escherichia \
  --species coli \
  --cpus "$THREADS" \
  --centre XXX \
  --compliant \
  --force \
  "$ASSEMBLY_FASTA"
  #the input file for Prokka is the assembled genome in FASTA format


echo ""
echo "  QC reports:      $QC_DIR"
echo "  Assembly:         $ASSEMBLY_FASTA"
echo "  QUAST report:      $QUAST_DIR/report.txt"
echo "  Prokka annotation:  $PROKKA_DIR/${ACCESSION}.gff"
echo ""

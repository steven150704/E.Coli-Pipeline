# E. coli Bacterial Genomics Pipeline

An end-to-end bacterial genomics pipeline that downloads public sequencing data from the NCBI Sequence Read Archive (SRA), performs read quality control and trimming, assembles and annotates a bacterial genome, and performs BLASTP sequence similarity searches on selected annotated proteins using NCBI's protein database.

The pipeline was developed using *Escherichia coli* K-12 MG1655 paired-end Illumina sequencing reads (SRA accession **SRR1030394**) and was run on Northeastern University's Explorer high-performance computing (HPC) cluster.

Two implementations are included:

- **Bash pipeline:** The original implementation, using individual command-line tools and shell scripts to execute each analysis stage.
- **Nextflow pipeline:** A DSL2 workflow implementation that organizes the same analysis stages into modular processes and supports execution through Slurm.

## Pipeline Overview

Both implementations follow the same general analysis stages, but organize some steps differently. The Nextflow workflow runs raw-read FastQC alongside trimming, then runs trimmed-read FastQC alongside assembly. After assembly, QUAST and Prokka run as independent branches; BLASTP validation follows Prokka annotation. The original Bash script runs the stages sequentially.

**Nextflow workflow structure**

```mermaid
flowchart TD
    A[NCBI SRA download] --> B[Raw-read FastQC]
    A --> C[Cutadapt trimming]
    C --> D[Trimmed-read FastQC]
    C --> E[SPAdes assembly]
    E --> F[QUAST assembly assessment]
    E --> G[Prokka genome annotation]
    G --> H[BLASTP similarity searches]
```

### Results at a Glance

Results below are from the *E. coli* K-12 MG1655 run (SRR1030394):

| Metric | Result |
|---|---:|
| Paired-end read pairs downloaded | 2,720,956 |
| Read pairs retained after trimming | 2,693,392 (99.0%) |
| Contigs ≥500 bp | 63 |
| Assembly N50 | 165,107 bp |
| Largest contig | 414,105 bp |
| Annotated CDS | 4,249 |

### Software and Tools

| Stage | Tool | Purpose |
|---|---|---|
| Read download | SRA Toolkit 3.4.1 | Download paired-end sequencing reads from NCBI SRA |
| Initial quality control | FastQC 0.13.0 | Evaluate raw sequencing read quality |
| Read trimming | Cutadapt 5.2 | Remove adapter sequences and low-quality bases |
| Post-trimming quality control | FastQC 0.13.0 | Evaluate read quality after trimming |
| Genome assembly | SPAdes 4.0.0 | Perform de novo genome assembly using the `--isolate` option |
| Assembly quality control | QUAST 5.3.0 | Evaluate assembly statistics and quality |
| Genome annotation | Prokka 1.15.6 | Annotate assembled contigs |
| Gene validation | Biopython 1.88 and NCBI BLASTP | Compare selected annotated protein sequences against NCBI's protein database |

Software dependencies are managed through the Conda environment defined in `environment.yml`.

## Repository Structure

```text
Ecoli_Pipeline/
├── data/
│   ├── raw/
│   └── trimmed/
├── images/
│   ├── fastqc_before.png
│   ├── fastqc_after.png
│   └── quast_report.png
├── scripts/
│   ├── gene_validation.py
│   └── run_pipeline.sh
├── nextflow/
│   ├── main.nf
│   ├── nextflow.config
│   └── modules/
│       ├── cutadapt.nf
│       ├── download.nf
│       ├── fastqc.nf
│       ├── prokka.nf
│       ├── quast.nf
│       ├── spades.nf
│       └── validate.nf
├── results/
│   ├── bash/
│   │   ├── assembly/
│   │   ├── blast_validation/
│   │   ├── fastqc/
│   │   ├── logs/
│   │   ├── prokka/
│   │   └── quast/
│   └── nextflow/
│       ├── assembly/
│       ├── blast_validation/
│       ├── fastqc/
│       ├── logs/
│       ├── prokka/
│       └── quast/
├── environment.yml
├── SETUP_GUIDE.md
└── README.md
```

Large sequencing files, intermediate files, and selected pipeline outputs are excluded from Git tracking through `.gitignore`. HPC-specific Slurm scripts and local configuration files are also excluded.

## Running the Pipeline

Detailed setup instructions, including HPC configuration and Slurm execution, are provided in [SETUP_GUIDE.md](SETUP_GUIDE.md).

### 1. Environment Setup

Clone the repository and create the Conda environment:

```bash
git clone https://github.com/steven150704/E.Coli-Pipeline.git
cd E.Coli-Pipeline

conda env create -f environment.yml
conda activate ecoli-pipeline
```

### 2. Bash Implementation

The original Bash implementation runs the first seven stages through `scripts/run_pipeline.sh`. Gene validation is then performed separately using `scripts/gene_validation.py`.

Run from the repository root:

```bash
bash scripts/run_pipeline.sh SRR1030394
python scripts/gene_validation.py SRR1030394
```

The Bash pipeline uses eight threads by default. This can be changed with `THREADS` at the top of `run_pipeline.sh`.

A complete run takes approximately one hour, with SPAdes requiring the greatest memory allocation (approximately 5 GB).

### 3. Nextflow Implementation

The Nextflow implementation uses DSL2 to organize the workflow into individual modules. Each module defines a process for a specific analysis stage, while `main.nf` connects the processes into the complete workflow.

The workflow uses Conda for software dependencies and supports execution through the Slurm scheduler on Northeastern's Explorer HPC cluster.

It requires Nextflow (tested with 25.04.6) and the `ecoli-pipeline` Conda environment from step 1, expected at `$HOME/.conda/envs/ecoli-pipeline`.

Run the workflow from the repository root:

```bash
nextflow run nextflow/main.nf -profile slurm -ansi-log false
```

To resume a previously executed workflow and reuse successfully completed processes:

```bash
nextflow run nextflow/main.nf -profile slurm -resume -ansi-log false
```

The default SRA accession and output directory are defined in `nextflow/nextflow.config`. The workflow publishes results under `results/nextflow/`.

Nextflow manages process execution, dependencies, and intermediate files. Successfully completed processes can be reused when a workflow is resumed, avoiding unnecessary reruns of upstream analysis stages.

## Bash vs. Nextflow

| | Bash (original implementation) | Nextflow (DSL2 implementation) |
|---|---|---|
| Workflow structure | Shell script runs the analysis stages sequentially | Modular processes connected in `main.nf` |
| Gene validation | Separate command after the main script | Included as the final workflow process |
| Execution | Run the script and then validation | One Nextflow command launches the workflow |
| Slurm execution | Submit the Bash script as a batch job | Nextflow submits individual processes through the Slurm executor |
| Resuming work | Rerun the script; existing downloads may need to be handled manually | `-resume` can reuse successfully completed processes from the execution cache |
| Published results | `results/bash/` | `results/nextflow/` |

The two implementations produce separate result directories so their outputs can be inspected independently. In the Nextflow workflow, QUAST and Prokka are independent processes after SPAdes completes; the Bash script executes these stages sequentially.

## Results

The following results describe the analysis of *E. coli* K-12 MG1655 using accession **SRR1030394**.

### Sequencing Data

The SRA run contained:

- **2,720,956 paired-end read pairs**
- Raw read lengths ranging from **32–251 bp**

### Read Quality Control and Trimming

FastQC was used to evaluate sequencing quality before and after trimming. Cutadapt removed adapter sequences and low-quality bases.

A total of **2,693,392 read pairs (99.0%)** were retained following trimming.

The FastQC reports showed improvements in read quality following adapter and quality trimming.

**Before trimming**

![FastQC before trimming](images/fastqc_before.png)

**After trimming**

![FastQC after trimming](images/fastqc_after.png)

### Genome Assembly

SPAdes was used to assemble the trimmed paired-end reads with the `--isolate` option.

QUAST was used to evaluate the resulting assembly.

| Assembly statistic | Result |
|---|---:|
| Total contigs | 181 |
| Contigs ≥500 bp | 63 |
| Total length (contigs ≥500 bp) | 4,558,617 bp |
| Total assembly length | 4,594,355 bp |
| Largest contig | 414,105 bp |
| N50 | 165,107 bp |
| N90 | 57,161 bp |
| L50 | 10 |
| L90 | 29 |
| GC content | 50.74% |
| auN | 173,552.8 |
| N's per 100 kbp | 0.00 |

**QUAST assembly report**

![QUAST report](images/quast_report.png)

### Genome Annotation

Prokka was used to annotate the assembled contigs.

The annotation included:

| Annotation statistic | Result |
|---|---:|
| Contigs ≥200 bp | 164 |
| Total annotated sequence length | 4,591,778 bp |
| CDS | 4,249 |
| Total genes | 4,360 |
| tRNA | 87 |
| rRNA | 23 |
| tmRNA | 1 |
| Repeat regions | 2 |

A total of 37 annotated features contained a transposase-related product.

Prokka was run with the `--centre XXX` and `--compliant` options. Contigs shorter than 200 bp were excluded from annotation, and contigs were renamed sequentially. The annotation used the locus tag prefix `JMNPJCBC_`.

### BLAST Gene Validation

Five selected annotated protein sequences were compared against NCBI's non-redundant protein database using BLASTP.

The Python validation script uses Biopython to extract protein translations from the Prokka GenBank annotation file and submit the selected sequences to NCBI. The script runs the five searches sequentially and includes a 10-second delay between requests.

The following results summarize the top BLAST matches:

| Target gene | Locus tag | Top match | Percent identity | Query coverage | E-value |
|---|---|---|---:|---:|---:|
| AmpC beta-lactamase | JMNPJCBC_00531 | BlaEC family class C beta-lactamase | 100.0% | 100.0% | 0.0 |
| MazF toxin | JMNPJCBC_00867 | Endoribonuclease MazF | 100.0% | 100.0% | 5.30 × 10⁻⁷⁷ |
| ISNCY transposase | JMNPJCBC_00999 | ISNCY family transposase | 100.0% | 100.0% | 0.0 |
| Hemolysin E | JMNPJCBC_01680 | Hemolytic protein Hly | 100.0% | 100.0% | 0.0 |
| TEM beta-lactamase | JMNPJCBC_03222 | Class A beta-lactamase | 99.6% | 100.0% | 1.46 × 10⁻¹⁷⁹ |

The results show strong sequence similarity for the selected targets. However, a high-scoring BLAST match does not independently establish gene identity or biological function.

In particular, the TEM beta-lactamase sequence's top match was annotated as a class A beta-lactamase from *Vibrio parahaemolyticus*, rather than a specifically identified TEM enzyme. Similarly, the ISNCY transposase search returned related RpnE records among its matches. These results illustrate why BLAST output should be interpreted alongside annotation and biological context.

The complete BLAST results, including hit descriptions and accession identifiers, are available in:

- `results/bash/blast_validation/gene_validation_results.csv`
- `results/nextflow/blast_validation/gene_validation_results.csv`

NCBI BLAST requests can take several minutes or longer to complete. The Nextflow `VALIDATE` process is configured for one process-level retry if the process exits with a failure. This does not retry an individual BLAST request handled as an exception by the Python script.

## Implementation Notes and Limitations

- **Reference-based annotation:** Prokka relies on existing reference databases and automated annotation, so predicted gene functions should be interpreted with appropriate caution.
- **Gene selection:** The validation script uses name-based matching to identify selected annotated CDS features. This approach selects the first matching feature and may not always distinguish between similarly annotated genes.
- **Remote BLAST searches:** Gene validation depends on NCBI's remote BLAST service. Search duration and returned results may vary.
- **Software versions:** The Conda environment specifies the required packages, but the environment is not fully version-pinned.
- **Workflow execution:** The Nextflow implementation supports Slurm execution and process resumption. Its configuration is tailored to the Explorer HPC environment.

## Future Improvements

Potential next steps for extending the project include:

- Add automated tests for workflow processes and validation-script behavior.
- Make gene selection more specific than matching annotated product names, and report ambiguous or missing matches explicitly.
- Expand the workflow to additional bacterial accessions to assess how reliably it handles different input datasets.
- Improve portability by documenting and testing scheduler and resource settings on HPC systems beyond Explorer.

## Data Source

Sequencing data were obtained from the National Center for Biotechnology Information Sequence Read Archive:

- **Organism:** *Escherichia coli* K-12 MG1655
- **SRA accession:** SRR1030394
- **Source:** [NCBI Sequence Read Archive](https://www.ncbi.nlm.nih.gov/sra/SRR1030394)

## Acknowledgments

This project was developed using publicly available sequencing data and open-source bioinformatics tools, including SRA Toolkit, FastQC, Cutadapt, SPAdes, QUAST, Prokka, Nextflow, and Biopython.
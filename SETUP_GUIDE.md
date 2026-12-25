# Setup Guide

This guide explains how to install the software required to run the *E. coli* Bacterial Genomics Pipeline. It covers three environments: an HPC cluster using Slurm (used for the final run), Apple Silicon Macs (used during development), and Intel Mac / Linux / WSL2.

The repository includes two pipeline implementations:

- **Bash:** The original implementation, using shell scripts to execute the analysis stages.
- **Nextflow:** A DSL2 workflow implementation that organizes the same stages into modular processes and supports Slurm execution.

**Choose the implementation you want to run:**

- **Bash:** Follow Sections 1–4 and Section 6 for gene validation.
- **Nextflow:** Follow Sections 1–3 and Section 5. Gene validation is already included in the workflow, so Section 6 is not needed separately.

---

## Prerequisites

- [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or Anaconda installed (on an HPC cluster this is usually available as a module).
- Git.
- Approximately 10 GB of free disk space (raw reads, trimmed reads, and assembly output require several gigabytes of storage).
- macOS, Linux, or WSL2 on Windows.

Nextflow is additionally required to run the Nextflow implementation. It must be installed or provided through an available cluster module and accessible in your system's PATH.

---

## Tested Environments

This pipeline has been tested on:

- **HPC cluster** (Linux, Slurm): Full run on SRR1030394.
- **macOS Sequoia (Apple Silicon M4)**: Environment creation and development using Miniconda and Rosetta 2.

In both cases, the Conda environment was created from `environment.yml`.

---

## 1. Clone the Repository

```bash
git clone https://github.com/steven150704/E.Coli-Pipeline
cd E.Coli-Pipeline
```

---

## 2. Create the Environment

Choose the section that matches your machine.

### Option A: HPC Cluster (Slurm)

Heavy steps (environment creation, assembly, and annotation) should run on a compute node, not the login node.

**Step 1: Get an interactive compute node**

```bash
srun --partition=short --cpus-per-task=4 --mem=16G --time=02:00:00 --pty /bin/bash
```

Partition names and limits vary by cluster. Check your cluster's documentation.

**Step 2: Load Conda and create the environment**

```bash
module avail miniconda          # find the exact module name on your cluster
module load <miniconda module>
conda env create -f environment.yml
```

**Step 3: Activate the environment**

```bash
eval "$(conda shell.bash hook)"
conda activate ecoli-pipeline
```

The `eval` line is needed because `conda activate` fails on many clusters with `Run 'conda init' before 'conda activate'` until Conda is hooked into the shell. It is also required inside batch scripts.

No `CONDA_SUBDIR` workaround is needed on Linux.

**Step 4: Verify Nextflow availability**

If you intend to run the Nextflow implementation, verify that Nextflow is available:

```bash
nextflow -version
```

Nextflow is separate from the Conda environment unless explicitly included in that environment. It must be installed or provided through a cluster module.

### Option B: Apple Silicon (M1/M2/M3/M4) Macs

Several tools used in this pipeline, including **Prokka** and **QUAST**, are distributed through Bioconda as Intel (`osx-64`) builds. On Apple Silicon Macs, Conda must therefore install these packages using Rosetta 2.

**Step 1: Install Rosetta 2 (if not already installed)**

```bash
softwareupdate --install-rosetta --agree-to-license
```

**Step 2: Create the Conda environment**

Force Conda to resolve Intel packages while creating the environment.

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
conda activate ecoli-pipeline
```

**Step 3: Lock the environment to `osx-64`**

This ensures future package installations within this environment continue using Intel-compatible builds.

```bash
conda config --env --set subdir osx-64
```

**Step 4: Verify the platform**

```bash
conda info | grep platform
```

The output should report:

```text
platform : osx-64
```

> **Why this matters:** Without forcing the environment to use `osx-64`, Conda may fail to resolve Prokka and QUAST or install incompatible packages. Locking the environment to `osx-64` avoids these issues while leaving your other Conda environments unaffected.

### Option C: Intel Mac, Linux, and WSL2

No additional configuration is required. This option has not yet been tested.

```bash
conda env create -f environment.yml
conda activate ecoli-pipeline
```

---

## 3. Verify the Installation

After activating the environment, verify that the required tools were installed successfully.

```bash
fasterq-dump --version
fastqc --version
cutadapt --version
spades.py --version
quast.py --version
prokka --version
```

If any command returns `command not found`, verify that the Conda environment is activated (`conda activate ecoli-pipeline`) and that the environment finished installing without errors.

If you intend to run Nextflow, also verify its installation:

```bash
nextflow -version
```

---

## 4. Run the Bash Pipeline

The original Bash implementation runs the first seven stages through `scripts/run_pipeline.sh`. Gene validation is performed separately using `scripts/gene_validation.py`.

Run the pipeline from the repository root. The scripts use relative paths, so running from another directory will create `data/` and `results/` in the wrong place.

### On a laptop or workstation

```bash
bash scripts/run_pipeline.sh <SRA_ACCESSION>
```

Use the accession number that you would like to run the pipeline on.

### On a Slurm cluster (recommended for the full dataset)

Create a batch script, for example `run_pipeline.sbatch`, and edit the project path to match your cluster:

```bash
#!/bin/bash
#SBATCH --job-name=ecoli
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=ecoli_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=<your email>

module load <miniconda module>
eval "$(conda shell.bash hook)"
conda activate ecoli-pipeline
cd /path/to/E.Coli-Pipeline
bash scripts/run_pipeline.sh <SRA_ACCESSION>
```

Submit and monitor it:

```bash
sbatch run_pipeline.sbatch
squeue -u $USER                     # running (R) or pending (PD)
tail -f ecoli_<jobid>.log           # live progress
sacct -j <jobid> --format=JobID,State,Elapsed
```

A successful run ends with `Pipeline complete.` in the log. Peak memory use for this dataset is about 5 GB, so the 32 GB request can be reduced. The job runs on its own, so you can log out while it works.

> **Note:** `fasterq-dump` will not overwrite existing files. If you rerun the pipeline in the same folder, empty `data/raw/` first.

---

## 5. Run the Nextflow Pipeline

The Nextflow implementation uses DSL2 to organize the pipeline into modular processes. The workflow is defined in `nextflow/main.nf`, with individual analysis stages defined in `nextflow/modules/`.

The configuration in `nextflow/nextflow.config` manages process resources, Conda dependencies, output directories, and the Slurm execution profile.

The Nextflow implementation is configured for execution on an HPC cluster with Slurm.

### Step 1: Verify Nextflow

After connecting to the cluster and activating the required Conda environment, verify that Nextflow is available:

```bash
nextflow -version
```

### Step 2: Verify the Conda environment path

The Nextflow configuration uses the Conda environment located at:

```text
$HOME/.conda/envs/ecoli-pipeline
```

Make sure the environment was created at this location. You can verify it with:

```bash
conda env list
```

If the environment is listed at a different location, update the `conda` path in `nextflow/nextflow.config` to match.

### Step 3: Submit the workflow

Create a batch script, for example `run_nextflow.sbatch`:

```bash
#!/bin/bash
#SBATCH --job-name=ecoli_nextflow
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=nf_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=<your email>

module load <miniconda module>
eval "$(conda shell.bash hook)"
conda activate ecoli-pipeline

cd /path/to/E.Coli-Pipeline

nextflow run nextflow/main.nf -profile slurm -ansi-log false
```

Replace the module name, email address, and project path with the appropriate values for your cluster.

Submit and monitor the workflow:

```bash
sbatch run_nextflow.sbatch
squeue -u $USER
tail -f nf_<jobid>.log
sacct -j <jobid> --format=JobID,State,Elapsed
```

The batch script resources are for the Nextflow launcher. Individual pipeline processes request their own resources through `nextflow/nextflow.config`.

### Step 4: Change the SRA accession (optional)

The default accession is `SRR1030394`, as defined in `nextflow/nextflow.config`.

To run a different accession, specify it when launching Nextflow:

```bash
nextflow run nextflow/main.nf \
    -profile slurm \
    --accession SRR1030394 \
    -ansi-log false
```

Replace `SRR1030394` with the accession you want to analyze.

### Step 5: Resume a previous workflow

If a workflow is interrupted or needs to be resumed, add `-resume` to the Nextflow command:

```bash
nextflow run nextflow/main.nf -profile slurm -resume -ansi-log false
```

Nextflow uses its execution cache to reuse successfully completed processes when possible, avoiding unnecessary reruns of upstream stages.

### Step 6: Locate the results

Nextflow publishes its outputs under:

```text
results/nextflow/
```

The directory contains the outputs from the individual pipeline stages, including:

- `assembly/`
- `blast_validation/`
- `fastqc/`
- `logs/`
- `prokka/`
- `quast/`

Intermediate execution files and the Nextflow work directory are managed separately from the published results.

**Note:** Gene validation is included as the final process in the Nextflow workflow. There is no need to run `scripts/gene_validation.py` separately when using this implementation.

---

## 6. Run Gene Validation (Bash Implementation Only)

After the Bash pipeline finishes, run the BLASTP validation script from the repository root:

```bash
python scripts/gene_validation.py SRR1030394
```

This submits protein sequences to NCBI's remote BLAST service, so it requires internet access and may take several minutes or longer per gene.

The script runs the five searches sequentially and waits 10 seconds between requests.

On a cluster, run it as a batch job by copying the batch script from the Bash pipeline section above and changing the last line to:

```bash
python -W ignore scripts/gene_validation.py <SRA_ACCESSION>
```

The `-W ignore` flag hides Biopython parser warnings about the GenBank file. This step needs far fewer resources than the main pipeline, so `--cpus-per-task=1` and `--mem=4G` are sufficient.

For the Bash implementation, results are written to:

```text
results/bash/blast_validation/gene_validation_results.csv
```

For the Nextflow implementation, gene validation is included as the final workflow process. Its output is written to:

```text
results/nextflow/blast_validation/gene_validation_results.csv
```

The Nextflow `VALIDATE` process is configured to retry once if the process fails. This is a process-level retry managed by Nextflow, not an individual BLAST request timeout or retry in the Python script.

---

## Troubleshooting

### `CondaError: Run 'conda init' before 'conda activate'`

Hook Conda into the current shell first:

```bash
eval "$(conda shell.bash hook)"
conda activate ecoli-pipeline
```

---

### `conda env create` fails on Apple Silicon

Ensure that `CONDA_SUBDIR=osx-64` is specified **before** running `conda env create`.

If the environment was created without this setting, remove it and recreate it:

```bash
conda env remove -n ecoli-pipeline
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

---

### Prokka or QUAST fail to run on Apple Silicon

Verify that:

- Rosetta 2 is installed.
- The environment was created using `CONDA_SUBDIR=osx-64`.
- `conda config --env --set subdir osx-64` was run after activating the environment.

---

### `fasterq-dump` cannot download sequencing data

Check that:

- You have an active internet connection (some clusters restrict internet access on certain nodes).
- The SRA accession is valid.
- Sufficient disk space is available.
- `data/raw/` does not already contain files from a previous run.

Large SRA datasets require several gigabytes of temporary storage during download and extraction.

---

### `fastqc: error: unrecognized arguments: -o`

Some FastQC builds accept only the long option. The pipeline script uses `--outdir`, which works with all builds.

---

### Biopython fails with `Did not recognise the LOCUS line layout`

Prokka can produce GenBank files with LOCUS lines that cause parsing issues when contig names are long. `run_pipeline.sh` avoids this by running Prokka with `--centre XXX --compliant`.

If you see this error on a `.gbk` file produced without those flags, rerun Prokka with them.
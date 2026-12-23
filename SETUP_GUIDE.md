# Setup Guide

This guide explains how to install the software required to run the *E. coli* Bacterial Genomics Pipeline. It covers three environments: an HPC cluster using Slurm (what I used for the final run), Apple Silicon Macs (where I developed it), and Intel Mac / Linux / WSL2.

---

## Prerequisites

- [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or Anaconda installed (on an HPC cluster this is usually available as a module)
- Git
- Approximately 10 GB of free disk space (raw reads, trimmed reads, and assembly output require several gigabytes of storage)
- macOS, Linux, or WSL2 on Windows

---

## Tested Environments

This pipeline has been tested on:

- **HPC cluster** (Linux, Slurm) — full run on SRR1030394
- **macOS Sequoia (Apple Silicon M4)** with Miniconda and Rosetta 2 — environment creation and development

In both cases the Conda environment was created from `environment.yml`.

---

## 1. Clone the Repository

```bash
git clone https://github.com/steven150704/E.Coli-Pipeline
cd E.Coli-Pipeline
```

---

## 2. Create the Environment

Choose the section that matches your machine.

### Option A: HPC cluster (Slurm)

Heavy steps (environment creation, assembly, annotation) should run on a compute node, not the login node.

**Step 1: Get an interactive compute node**

```bash
srun --partition=short --cpus-per-task=4 --mem=16G --time=02:00:00 --pty /bin/bash
```

Partition names and limits vary by cluster. Check your cluster's documentation.

**Step 2: Load conda and create the environment**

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

The `eval` line is needed because `conda activate` fails on many clusters with `Run 'conda init' before 'conda activate'` until conda is hooked into the shell. It is also required inside batch scripts.

No `CONDA_SUBDIR` workaround is needed on Linux.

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

---

## 4. Run the Pipeline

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

## 5. Run Gene Validation

After the pipeline finishes, run the BLASTP validation script from the repository root:

```bash
python scripts/gene_validation.py SRR1030394
```

This submits protein sequences to NCBI's remote BLAST service, so it needs internet access and takes several minutes per gene. Each search is given 30 minutes and retried once if NCBI stalls.

On a cluster, run it as a batch job by copying the batch script from the pipeline step above and changing the last line from `bash scripts/run_pipeline.sh <SRA_ACCESSION>` to `python -W ignore scripts/gene_validation.py <SRA_ACCESSION>`. The `-W ignore` flag hides harmless Biopython parser warnings about the GenBank file. This step needs far fewer resources than the pipeline, so `--cpus-per-task=1` and `--mem=4G` are enough.

Results are written to `results/bash/blast_validation/gene_validation_results.csv`.

---

## Troubleshooting

### `CondaError: Run 'conda init' before 'conda activate'`

Hook conda into the current shell first:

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

Prokka writes a malformed GenBank `LOCUS` line when SPAdes contig names are long. `run_pipeline.sh` avoids this by running Prokka with `--centre XXX --compliant`. If you see this error on a `.gbk` file produced without those flags, rerun Prokka with them.

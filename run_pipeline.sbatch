#!/bin/bash
#SBATCH --job-name=amr-nf-head
#SBATCH --cpus-per-task=4            # head job also runs the (rate-limited) NCBI downloads and the nested funcscan driver
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/head_%j.out
#SBATCH --error=logs/head_%j.err
#
# Usage (from the launch directory, e.g. ~/amr_run):
#   mkdir -p logs && sbatch run_pipeline.sbatch params.hpc.yaml
# Relaunch after a failure/timeout with the same command: -resume skips finished work and the
# downloader retries only missing genomes.
set -euo pipefail
PARAMS=${1:-params.hpc.yaml}
PIPELINE_DIR=${PIPELINE_DIR:-$HOME/pipelines/bacterial-amr-genomes}
PROFILE=${PROFILE:-slurm,conda}      # slurm,singularity if Singularity/Apptainer is available (preferred)

source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate nextflow              # conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17

export NXF_OPTS='-Xms1g -Xmx6g'      # nested funcscan driver also needs heap
export NXF_CONDA_CACHEDIR=${NXF_CONDA_CACHEDIR:-$HOME/.nextflow/conda}
export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-$HOME/.nextflow/singularity}
export NXF_ANSI_LOG=false
# export NCBI_API_KEY=...            # optional: then ncbi_rps up to 9 in the params file

nextflow run "$PIPELINE_DIR/main.nf" \
    -profile "$PROFILE" \
    -params-file "$PARAMS" \
    -resume

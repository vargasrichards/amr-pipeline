#!/bin/bash
# Run the pipeline from the UCL CS submit host (askey). Do NOT qsub this script:
# Nextflow runs here and submits every task to SGE itself.
#
#   ssh askey
#   tmux new -s amr
#   cd /SAN/ugi/amr-genomic-trajectories/amr_run
#   bash run_on_askey.sh params.ucl_cs.yaml          # detach: Ctrl-b d; return: tmux attach -t amr
#
# Extra arguments go to nextflow, e.g.  bash run_on_askey.sh params.ucl_cs.yaml --max_genomes 20
set -euo pipefail

BASE=${BASE:-/SAN/ugi/amr-genomic-trajectories}
PIPELINE_DIR=${PIPELINE_DIR:-$BASE/amr-pipeline}
PROFILE=${PROFILE:-ucl_cs,conda}
PARAMS=${1:-params.ucl_cs.yaml}
[[ $# -gt 0 ]] && shift

die() { echo "ERROR: $*" >&2; exit 1; }

# ---- checks: fail here rather than at the first task
[[ -z "${JOB_ID:-}" ]] || die "this is running inside SGE job $JOB_ID on $(hostname). Run it with bash on askey, not qsub."
command -v qsub >/dev/null || die "qsub not found on $(hostname). Run this on askey."
if hosts=$(qconf -ss 2>/dev/null); then
    grep -qiE "^$(hostname -s)(\.|$)" <<<"$hosts" || die "$(hostname) is not an SGE submit host. Run this on askey."
fi
[[ -f "$PARAMS" ]] || die "params file '$PARAMS' not found in $PWD"
[[ -f "$PIPELINE_DIR/main.nf" ]] || die "no main.nf in $PIPELINE_DIR"
[[ -n "${TMUX:-}${STY:-}" ]] || echo "WARNING: not inside tmux/screen; the run stops if you disconnect." >&2

# ---- software
CONDA_SH=${CONDA_SH:-$BASE/miniforge3/etc/profile.d/conda.sh}
set +u                               # conda activation scripts may use unset variables
[[ -f "$CONDA_SH" ]] && source "$CONDA_SH"
command -v conda >/dev/null || die "conda not found (looked for $CONDA_SH)"
conda activate "${NXF_CONDA_ENV:-nextflow}" 2>/dev/null || true
set -u
command -v nextflow >/dev/null || die "nextflow not found. Create it once with:
  conda create -n nextflow -c conda-forge -c bioconda 'nextflow>=25.10.4' openjdk=17"

# ---- caches on the project store (same conda cache as the earlier runs, so built envs are reused)
export NXF_HOME=${NXF_HOME:-$BASE/.nextflow}
export NXF_CONDA_CACHEDIR=${NXF_CONDA_CACHEDIR:-$BASE/.nextflow/conda}
export CONDA_PKGS_DIRS=${CONDA_PKGS_DIRS:-$BASE/.conda/pkgs}
export NXF_OPTS=${NXF_OPTS:-'-Xms512m -Xmx2g'}

# --internet_executor sge: discovery and downloads run as SGE jobs, not on the shared login node
mkdir -p logs
LOG=logs/askey_$(date +%Y%m%d_%H%M%S).log
echo "host $(hostname) | params $PARAMS | log $LOG"
nextflow run "$PIPELINE_DIR/main.nf" \
    -profile "$PROFILE" \
    -params-file "$PARAMS" \
    -ansi-log false \
    -resume \
    --internet_executor sge \
    "$@" 2>&1 | tee "$LOG"

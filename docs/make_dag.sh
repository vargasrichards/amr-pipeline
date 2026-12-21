#!/usr/bin/env bash
# Regenerate docs/dag.mmd and the diagram in README.md from the pipeline code (no network, no tools needed).
#   bash docs/make_dag.sh            # rewrite docs/dag.mmd + README block
#   bash docs/make_dag.sh --check    # CI: fail if the committed diagram is stale
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
# verbose DAG: the default one merges unrelated channel operations into shared points (false edges)
echo 'dag { verbose = true }' > "$TMP/verbose.config"
# all optional branches on, so every process appears in the diagram (-preview: no genomes, so pangwes_min_genomes does not matter)
( cd "$TMP" && nextflow run "$REPO/main.nf" -c verbose.config -preview -stub -profile local \
      --species 'Streptococcus pneumoniae' --outdir out \
      --run_poppunk true --poppunk_denovo true --run_gubbins true --run_funcscan true --run_pangwes true \
      --run_phylo true --sources ncbi,bvbrc,atb \
      -with-dag dag_full.mmd -ansi-log false > preview.log 2>&1 ) || { cat "$TMP/preview.log"; exit 1; }
if [ "${1:-}" = "--check" ]; then
    python3 "$REPO/docs/make_dag.py" "$TMP/dag_full.mmd" --check "$REPO/docs/dag.mmd"
else
    python3 "$REPO/docs/make_dag.py" "$TMP/dag_full.mmd" --readme "$REPO/README.md" > "$REPO/docs/dag.mmd"
    echo "wrote docs/dag.mmd and updated README.md"
fi

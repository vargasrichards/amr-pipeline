#!/usr/bin/env bash
# run_tests.sh - plotting-track tests: (re)build fixtures, run bin/make_report.R on the S. pneumoniae fixture,
# the Klebsiella fixture and an empty directory, then run the unit/regression tests.
#
# Inputs : CARD_DIR and MOBILE_DIR (environment; defaults are the project folders next to the repo). When a
#          directory is absent the existing fixtures are used as they are.
#          ANNOT_DIR (optional, default tests/data/annotation_example): Annotation-track example outdir, also reported.
# Outputs: tests/plotting/out/{spn,kpn,empty,retrieval,annotation}_report/ and test output on stdout; exit 1 on failure.
# Usage  : bash tests/plotting/run_tests.sh   (needs Rscript with the amrplots R dependencies on PATH)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
CARD_DIR="${CARD_DIR:-$REPO/..}"
MOBILE_DIR="${MOBILE_DIR:-$REPO/../../mobile}"
ANNOT_DIR="${ANNOT_DIR:-$REPO/tests/data/annotation_example}"
OUT="$HERE/out"
mkdir -p "$OUT/empty_in"

args=()
[[ -d "$CARD_DIR/results" ]] && args+=(--card-dir "$CARD_DIR")
[[ -d "$MOBILE_DIR/genomead_output" ]] && args+=(--mobile-dir "$MOBILE_DIR")
if (( ${#args[@]} )); then Rscript "$HERE/make_fixtures.R" "${args[@]}" --out "$HERE/fixtures" > "$OUT/make_fixtures.log" 2>&1; fi

if [[ -d "$HERE/fixtures/spn" ]]; then   # 30 MB, not in git: rebuilt from the CARD analysis (skipped in CI)
  Rscript "$REPO/bin/make_report.R" --outdir "$HERE/fixtures/spn" --report-dir "$OUT/spn_report" \
    --species "Streptococcus pneumoniae" --fix-us-georgia true 2>&1 | tee "$OUT/spn_report.log" | tail -n 1
else
  echo "[run_tests] tests/plotting/fixtures/spn absent - S. pneumoniae regression checks skipped"
  rm -rf "$OUT/spn_report"
fi
Rscript "$REPO/bin/make_report.R" --outdir "$HERE/fixtures/kpn" --report-dir "$OUT/kpn_report" 2>&1 \
  | tee "$OUT/kpn_report.log" | tail -n 1
python3 "$HERE/make_population_fixture.py" --out "$HERE/fixtures/population" > /dev/null   # synthetic, deterministic
Rscript "$REPO/bin/make_report.R" --outdir "$HERE/fixtures/population" --report-dir "$OUT/population_report" \
  --species "Streptococcus pneumoniae" 2>&1 | tee "$OUT/population_report.log" | tail -n 1
Rscript "$REPO/bin/make_report.R" --outdir "$OUT/empty_in" --report-dir "$OUT/empty_report" 2>&1 \
  | tee "$OUT/empty_report.log" | tail -n 1
if [[ -d "$REPO/tests/data/qc" ]]; then   # Retrieval QC track example outputs (discover/, qc/, metadata/)
  Rscript "$REPO/bin/make_report.R" --outdir "$REPO/tests/data" --report-dir "$OUT/retrieval_report" 2>&1 \
    | tee "$OUT/retrieval_report.log" | tail -n 1
fi
if [[ -d "$ANNOT_DIR" ]]; then
  Rscript "$REPO/bin/make_report.R" --outdir "$ANNOT_DIR" --report-dir "$OUT/annotation_report" 2>&1 \
    | tee "$OUT/annotation_report.log" | tail -n 1
fi
Rscript "$HERE/test_amrplots.R" --repo "$REPO" --reports "$OUT"

#!/usr/bin/env bash
# run_spn_pbp.sh - run the CDC PBP beta-lactam MIC predictor (spn-pbp-amr, unchanged) on a batch of assemblies.
#
# Usage: run_spn_pbp.sh PREDICTOR_DIR GENOME [GENOME ...]
#   PREDICTOR_DIR  provision_spn_pbp.py output (read-only; may be a shared storeDir)
#   GENOME         <sample>.fna[.gz|.fasta|.fa]
# Writes <sample>.pbp.json (the predictor's own JSON, unmodified) for every genome it could type, and
# spn_pbp_status.tsv (sample, status, message). A failing genome is recorded and never fails the batch.
#
# The upstream scripts hard-code /predictor (their Docker install path) in two places: pw_wrapper.sh and
# bLactam_MIC_Rscripts/PBP_AA_sampledir_to_MIC_20180710.sh. Both are called by bare name, so task-local copies with
# /predictor replaced by PREDICTOR_DIR are put first on PATH. The PBP reference database (SPN_Reference_DB, <1 MB)
# is copied into the task and its three BLAST protein databases are built exactly as the upstream Dockerfile does,
# so PREDICTOR_DIR itself is only read. No other line of the predictor is changed.
set -euo pipefail
db=$(cd "$1" && pwd -P); shift
rm -rf refdb patched && cp -r "${db}/SPN_Reference_DB" refdb && chmod -R u+w refdb && mkdir -p patched
for g in 1A 2B 2X; do
    makeblastdb -in "refdb/SPN_bLactam_${g}-DB.faa" -dbtype prot -out "refdb/Blast_bLactam_${g}_prot_DB" > /dev/null
done
for f in pw_wrapper.sh bLactam_MIC_Rscripts/PBP_AA_sampledir_to_MIC_20180710.sh; do
    sed -e "s#/predictor/SPN_Reference_DB#${PWD}/refdb#g" -e "s#/predictor#${db}#g" "${db}/${f}" > "patched/$(basename "$f")"
done
chmod +x patched/*
export PATH="${PWD}/patched:${db}:${db}/bLactam_MIC_Rscripts:${PATH}"

printf 'sample\tstatus\tmessage\n' > spn_pbp_status.tsv
for g in "$@"; do
    s=$(basename "$g"); s=${s%.gz}; s=${s%.fna}; s=${s%.fasta}; s=${s%.fa}
    case "$g" in *.gz) gzip -cd "$g" > "${s}.input.fna" ;; *) cp -L "$g" "${s}.input.fna" ;; esac
    rm -rf "w_${s}"
    if SPN_PBP_WORK_DIR="${PWD}/w_${s}" spn_pbp_amr "${s}.input.fna" > "${s}.pbp.json.tmp" 2> "${s}.pbp.log"; then
        mv "${s}.pbp.json.tmp" "${s}.pbp.json"
        printf '%s\tok\t\n' "$s" >> spn_pbp_status.tsv
    else
        msg=$(grep -iE 'error|fail' "${s}.pbp.log" | tail -1 | tr '\t' ' ' | cut -c1-200 || true)
        printf '%s\tfailed\t%s\n' "$s" "$msg" >> spn_pbp_status.tsv
        echo "[spn-pbp-amr] ${s} failed: ${msg}" >&2
        rm -f "${s}.pbp.json.tmp"
    fi
    rm -rf "w_${s}" "${s}.input.fna" "${s}.pbp.log"
done

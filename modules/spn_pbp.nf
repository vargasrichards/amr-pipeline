// ---------------------------------------------------------------------------------------------
// CDC PBP beta-lactam MIC predictor for Streptococcus pneumoniae (docs/CONTRACT.md spn_pbp/, docs/MARKERS.md).
// Li et al. 2016 mBio 7:e00756-16; Li et al. 2017 BMC Genomics 18:621; packaged as GlobalPneumoSeq/spn-pbp-amr
// (the predictor of the GPS Pipeline and Pathogenwatch). The predictor is run unchanged; its JSON is collated verbatim.
//   SPN_PBP_DB       download the pinned release (params.spn_pbp_version) once into params.spn_pbp_store
//   SPN_PBP          bin/run_spn_pbp.sh on batches of S. pneumoniae genomes (params.annot_batch_size per task)
//   COLLATE_SPN_PBP  bin/collate_spn_pbp.py -> spn_pbp_predictions.tsv, spn_pbp_calls.tsv, spn_pbp_version.txt
// ---------------------------------------------------------------------------------------------

include { storeRetryGuard } from './store'

process SPN_PBP_DB {
    tag "spn-pbp-amr ${params.spn_pbp_version}"
    label 'internet'
    // -stub runs (e.g. env pre-builds) store under stub/ so placeholders never reach a real run
    storeDir { "${params.spn_pbp_store}/${workflow.stubRun ? 'stub/' : ''}${params.spn_pbp_version}" }

    input:
    val species   // trigger: only provisioned when the run has S. pneumoniae genomes

    output:
    path 'spn_pbp_amr', emit: db

    script:
    """
    ${storeRetryGuard(task, 'spn_pbp_amr')}
    provision_spn_pbp.py --version ${params.spn_pbp_version} --dest spn_pbp_amr
    """

    stub:
    """
    ${storeRetryGuard(task, 'spn_pbp_amr')}
    mkdir -p spn_pbp_amr
    printf 'item\\tversion\\turl\\tsha256\\nspn-pbp-amr\\t${params.spn_pbp_version}\\tstub\\tstub\\n' > spn_pbp_amr/provenance.tsv
    """
}

process SPN_PBP {
    tag "${meta.species} batch ${meta.batch} (${[genomes].flatten().size()})"
    label 'process_single'
    time { 1.h * task.attempt + 1.min * 30 * [genomes].flatten().size() }
    publishDir "${params.outdir}/spn_pbp", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.tar') && params.publish_raw ? "raw/${fn}" : null }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')
    path db

    output:
    path 'spn_pbp_*.tar',       emit: json
    path 'spn_pbp_status.tsv',  emit: status

    script:
    def arc = "spn_pbp_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    run_spn_pbp.sh ${db} genomes/*
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.pbp.json; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """

    stub:
    def arc = "spn_pbp_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    printf 'sample\\tstatus\\tmessage\\n' > spn_pbp_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        printf '{"pbp1a":"0","pbp2b":"0","pbp2x":"0","penMic":"<= 0.03","penMeningitis":"S","penNonMeningitis":"S","amxMic":"<= 0.03","amx":"S","memMic":"<= 0.06","mem":"S","ctxMic":"<= 0.03","ctxMeningitis":"S","ctxNonMeningitis":"S","croMic":"<= 0.03","croMeningitis":"S","croNonMeningitis":"S","cxmMic":"<= 0.5","cxm":"S"}' > "\$s.pbp.json"
        printf '%s\\tok\\t\\n' "\$s" >> spn_pbp_status.tsv
    done
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.pbp.json; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """
}

process COLLATE_SPN_PBP {
    tag "spn-pbp-amr"
    label 'process_single'
    publishDir "${params.outdir}/spn_pbp", mode: params.publish_mode

    input:
    path jsons,  stageAs: 'json/*'
    path status, stageAs: 'status/s*.tsv'
    path db

    output:
    path 'spn_pbp_predictions.tsv', emit: predictions
    path 'spn_pbp_calls.tsv',       emit: calls
    path 'spn_pbp_version.txt',     emit: version

    script:
    """
    mkdir -p json
    collate_spn_pbp.py --json json --status status --provenance ${db}/provenance.tsv --outdir .
    """

    stub:
    """
    mkdir -p json
    collate_spn_pbp.py --json json --status status --provenance ${db}/provenance.tsv --outdir .
    """
}

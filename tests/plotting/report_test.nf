#!/usr/bin/env nextflow
// report_test.nf - stand-alone harness for modules/report.nf (plotting track tests only; main.nf wires REPORT
// for real). Stages every CONTRACT table found below --fixture (per_genome/ excluded) and runs REPORT.
// Usage: nextflow run tests/plotting/report_test.nf --fixture tests/plotting/fixtures/kpn --outdir /tmp/rep [-stub]

params.fixture           = "${projectDir}/fixtures/kpn"
params.outdir            = "${projectDir}/out/nf_report"
params.publish_mode      = 'copy'
params.species           = null
params.report_min_n      = 10
params.report_bin_years  = 5
params.min_completeness  = 90
params.max_contamination = 5

include { REPORT } from '../../modules/report.nf'

workflow {
    tables = channel.fromPath("${params.fixture}/**.tsv")
        .filter { f -> !f.toString().contains('/per_genome/') }
        .collect()
    REPORT(tables, file("${projectDir}/../../assets/amrplots"), file("${projectDir}/../../assets/marker_sets"))
    REPORT.out.index.view { f -> "index: ${f}" }
}

// ---------------------------------------------------------------------------------------------
// REPORT: figures, tables and an index from the CONTRACT tables (bin/make_report.R + assets/amrplots).
// Every figure whose inputs are absent or too small is skipped and listed as skipped in report_index.md,
// so the process can run on any subset of tables (e.g. run_rgi = false, run_genomad = false).
//
// input  tables      : flat list of CONTRACT tables (distinct basenames; not the per_genome/ files), e.g.
//                      candidates.tsv qc_summary.tsv metadata.tsv phenotypes_collapsed.tsv
//                      amrfinder_{hits,presence,class_presence,genome_summary}.tsv rgi_*.tsv
//                      genomad_elements.tsv genomad_genome_summary.tsv amr_locations.tsv
//                      class_concordance.tsv gene_concordance.tsv discordant_calls.tsv
//                      bvbrc_amr_phenotypes.tsv amrrules_markers.tsv amrrules_coverage.tsv
//                      amrrules_genome_summary.tsv card_drugs.tsv
//                      spn_pbp_predictions.tsv spn_pbp_calls.tsv (genotype vs lab: docs/MARKERS.md)
//        amrplots    : assets/amrplots (R module + antibiotics.tsv)
// output figures     : report/figures/<name>.png (300 dpi) + .pdf
//        tables      : report/tables/<name>.tsv
//        index       : report/report_index.md
//        log         : report/report.log
// params species, report_min_n, report_bin_years, min_completeness, max_contamination, publish_mode, outdir
// ---------------------------------------------------------------------------------------------

process REPORT {
    tag "report"
    label 'process_low'
    publishDir "${params.outdir}", mode: params.publish_mode
    conda 'conda-forge::r-base=4.5 conda-forge::r-tidyverse=2.0.0 conda-forge::r-sf=1.1 conda-forge::r-rnaturalearth=1.2.0 conda-forge::r-rnaturalearthdata=1.0.0 conda-forge::r-countrycode=1.9.0 conda-forge::r-patchwork=1.3.2 conda-forge::r-ggnewscale=0.5.2 conda-forge::r-ggh4x=0.3.1 conda-forge::r-ggrepel=0.9.8 conda-forge::r-pnwcolors=0.1.0 conda-forge::r-ggmuller=0.7.0 conda-forge::r-ape=5.8'

    input:
    path tables, stageAs: 'tables/*'
    path amrplots

    output:
    path 'report/figures/*',        emit: figures, optional: true
    path 'report/tables/*',         emit: tables,  optional: true
    path 'report/report_index.md',  emit: index
    path 'report/report.log',       emit: log

    script:
    def species = params.species ? "--species '${params.species}'" : ''
    """
    mkdir -p report tables
    make_report.R \\
        --outdir tables \\
        --report-dir report \\
        ${species} \\
        --amrplots-dir ${amrplots} \\
        --min-n ${params.report_min_n} \\
        --bin-years ${params.report_bin_years} \\
        --min-completeness ${params.min_completeness} \\
        --max-contamination ${params.max_contamination} \\
        --area-group ${params.report_area_group} --area-location '${params.report_area_location}' \\
        --area-palette ${params.report_area_palette} --area-top ${params.report_area_top} \\
        --time-drugs '${params.report_time_drugs}' --time-min-n ${params.report_time_min_n} \\
        --time-max-drugs ${params.report_time_max_drugs} \\
        --muller-drug '${params.report_muller_drug}' --muller-location '${params.report_muller_location}' \\
        --muller-bin-years ${params.report_muller_bin_years} --tree-cluster '${params.report_tree_cluster}' \\
        --tree-top ${params.report_tree_top} --tree-min-tips ${params.report_tree_min_tips} \\
        --tree-drugs '${params.report_tree_drugs}' --tree-max-drugs ${params.report_tree_max_drugs} \\
        --tree-classes ${params.report_tree_classes} --tree-origin ${params.report_tree_origin} \\
        --tree-origin-drug '${params.report_tree_origin_drug}' \\
        --origin-top-classes ${params.report_origin_top_classes} \\
        2> report/report.log || { cat report/report.log >&2; exit 1; }
    cat report/report.log >&2
    """

    stub:
    """
    mkdir -p report/figures report/tables
    touch report/figures/qc_overview.png report/figures/qc_overview.pdf report/tables/class_prevalence.tsv
    printf '# AMR genome report\\n\\n(stub run)\\n' > report/report_index.md
    echo 'stub' > report/report.log
    """
}

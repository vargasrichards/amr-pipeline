// ---------------------------------------------------------------------------------------------
// Species-level assembly discovery (NCBI Datasets v2 + BV-BRC) with quality tiers from REPORTED metrics.
// Output selected_accessions.txt feeds FETCH_RESOLVE unchanged (one accession per line); with sources ...,atb the
// selected AllTheBacteria assemblies go to selected_atb.tsv (ATB_DOWNLOAD, modules/atb.nf).
// Only assemblies at params.assembly_levels (default complete,chromosome: whole, closed genomes) are selected.
// Schemas: docs/CONTRACT.md (discover/candidates.tsv).  Script: bin/discover_assemblies.py
// ---------------------------------------------------------------------------------------------

process DISCOVER {
    tag "${target}"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/discover", mode: params.publish_mode, saveAs: { fn -> file(fn).name }

    input:
    val target          // species name (params.species) or NCBI taxid/name (params.taxon); used for the tag only
    path atb_table      // discover/atb_genomes.tsv from ATB_QUERY, or [] (no atb in params.sources)

    output:
    path 'discover/candidates.tsv',            emit: candidates
    path 'discover/selected_accessions.txt',   emit: accessions
    path 'discover/discover_summary.txt',      emit: summary
    path 'discover/ncbi_reports.tsv',          emit: ncbi_reports
    path 'discover/bvbrc_genomes.tsv',         emit: bvbrc_genomes
    path 'discover/discover_provenance.json',  emit: provenance
    path 'discover/run_studies.tsv',           emit: run_studies, optional: true
    path 'discover/selected_atb.tsv',          emit: atb_selected, optional: true

    script:
    def tgt   = params.species ? "--species '${params.species}'" : "--taxon '${params.taxon}'"
    def unass = params.include_unassessed.toString() == 'true' ? 'true' : 'false'
    def atyp  = params.allow_atypical.toString() == 'true' ? '--allow-atypical' : ''
    def atb   = atb_table ? "--atb-table ${atb_table}" : ''
    def projects = "--project-max ${params.project_max_genomes ?: 0} --project-balance ${params.project_balance ?: false} " +
                   "--oldest-frac ${params.oldest_frac ?: 0} " +
                   "--resolve-run-studies ${params.resolve_run_studies ?: false} " +
                   "--assembly-only-projects '${params.assembly_only_projects ?: 'PRJNA514245'}'"
    """
    discover_assemblies.py ${tgt} \\
        --outdir discover \\
        --sources ${params.sources} ${atb} \\
        --min-tier ${params.min_tier} \\
        --assembly-levels '${params.assembly_levels}' \\
        --include-unassessed ${unass} ${atyp} \\
        --max-genomes ${params.max_genomes} \\
        --seed ${params.sample_seed} \\
        ${projects} \\
        --high-min-completeness ${params.high_min_completeness} \\
        --high-max-contamination ${params.high_max_contamination} \\
        --high-max-contigs ${params.high_max_contigs} \\
        --min-completeness ${params.min_completeness} \\
        --max-contamination ${params.max_contamination} \\
        --max-contigs ${params.max_contigs} \\
        --min-n50 ${params.min_n50} \\
        --rps ${params.ncbi_rps}
    """

    stub:
    // synthetic records through the same tiering/selection code path; no network
    def tgt = params.species ? "--species '${params.species}'" : ''
    def atb = atb_table ? "--atb-table ${atb_table}" : ''
    def projects = "--project-max ${params.project_max_genomes ?: 0} --project-balance ${params.project_balance ?: false} " +
                   "--oldest-frac ${params.oldest_frac ?: 0} " +
                   "--resolve-run-studies ${params.resolve_run_studies ?: false}"
    """
    discover_assemblies.py --stub ${tgt} --outdir discover --max-genomes ${params.max_genomes} --seed ${params.sample_seed} ${projects} \\
        --assembly-levels '${params.assembly_levels}' --sources ${params.sources} ${atb}
    """
}

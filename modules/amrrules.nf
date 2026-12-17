// ---------------------------------------------------------------------------------------------
// AMRrules: organism-specific interpretation of AMRFinderPlus calls (docs/CONTRACT.md amrrules/, docs/MARKERS.md).
//   AMRRULES_DB  provision a pinned, offline AMRrules (params.amrrules_version) with the NCBI RefGene hierarchy of
//                the AMRFinderPlus database in use and CARD ontology/data params.amrrules_card_version.
//                storeDir: params.amrrules_store/<amrrules_version>_<amrfinder db version>; runs where the internet is.
//   AMRRULES     bin/run_amrrules.py: the unmodified engine on every genome (per-genome AMRFinderPlus tables, which
//                AMRFINDER_ORGANISM writes with --print_node), plus amrrules_markers.tsv and card_drugs.tsv.
// ---------------------------------------------------------------------------------------------

include { storeRetryGuard } from './store'

process AMRRULES_DB {
    tag "AMRrules ${params.amrrules_version} / AMRFinderPlus db ${dbver}"
    label 'internet'
    // -stub runs (e.g. env pre-builds) store under stub/ so placeholders never reach a real run
    storeDir { "${params.amrrules_store}/${workflow.stubRun ? 'stub/' : ''}${params.amrrules_version}_${dbver}" }

    input:
    tuple val(dbver), path(db)

    output:
    path 'amrrules_pkg', emit: pkg

    script:
    """
    ${storeRetryGuard(task, 'amrrules_pkg')}
    provision_amrrules.py --amrfinder-db ${db} --amrfinder-db-version ${dbver} \\
        --amrrules-version ${params.amrrules_version} --card-version ${params.amrrules_card_version} --dest amrrules_pkg
    """

    stub:
    """
    ${storeRetryGuard(task, 'amrrules_pkg')}
    mkdir -p amrrules_pkg/amrrules
    printf 'item\\tversion\\turl\\tsha256\\nAMRrules source\\t${params.amrrules_version}\\tstub\\tstub\\n' > amrrules_pkg/provenance.tsv
    """
}

process AMRRULES {
    tag "AMRrules"
    label 'process_single'
    memory { 8.GB * task.attempt }
    publishDir "${params.outdir}/amrrules", mode: params.publish_mode

    input:
    path tsvs,     stageAs: 'per_genome/*'
    path organism, stageAs: 'organism/org*.tsv'
    path pkg

    output:
    path 'amrrules_interpreted.tsv',     emit: interpreted
    path 'amrrules_genome_summary.tsv',  emit: summary
    path 'amrrules_markers.tsv',         emit: markers
    path 'amrrules_coverage.tsv',        emit: coverage
    path 'card_drugs.tsv',               emit: card_drugs
    path 'amrrules_version.txt',         emit: version

    script:
    """
    mkdir -p per_genome
    run_amrrules.py --pkg ${pkg} --per-genome per_genome --organism organism --outdir . \\
        --chunk-size ${params.amrrules_chunk_size}
    """

    stub:
    """
    printf 'Name\\tElement symbol\\tScope\\tvariation type\\tgene\\tmutation\\truleID\\tdrug\\tdrug class\\tphenotype\\tclinical category\\n' > amrrules_interpreted.tsv
    printf 'sample\\tdrug\\tdrug class\\tclinical category\\tphenotype\\tevidence grade\\tmarkers (non-S)\\tmarkers (no rule)\\tmarkers (S)\\truleIDs\\tcombo rules\\torganism\\n' > amrrules_genome_summary.tsv
    printf 'sample\\tdrug\\tdrug_class\\tmarker\\tbasis\\tamrfinder_scope\\tclinical_category\\tphenotype\\tevidence_grade\\trule_ids\\tcombo_rules\\torganism\\n' > amrrules_markers.tsv
    printf 'species\\tamrrules_organism\\truleset\\tn_rules\\tn_genomes\\n' > amrrules_coverage.tsv
    printf 'drug\\taro\\tdrug_class\\tancestors\\tsynonyms\\tcomponents\\n' > card_drugs.tsv
    cp ${pkg}/provenance.tsv amrrules_version.txt
    """
}

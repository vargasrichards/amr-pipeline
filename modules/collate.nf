// ---------------------------------------------------------------------------------------------
// Annotation collation (docs/CONTRACT.md amrfinder/, rgi/, genomad/, mge_amr/, compare/).
//   COLLATE_AMRFINDER  bin/collate_amrfinder.py  -> amrfinder_hits/presence/class_presence/genome_summary.tsv,
//                                                   organism_used.tsv, amrfinder_version.txt
//   COLLATE_RGI        bin/collate_rgi.py        -> rgi_hits/presence/class_presence/genome_summary.tsv,
//                                                   rgi_filter_report.txt, rgi_version.txt
//   COLLATE_GENOMAD    bin/collate_genomad.py    -> genomad_elements.tsv, genomad_genome_summary.tsv, genomad_version.txt
//   AMR_LOCATIONS      bin/amr_locations.py      -> mge_amr/amr_locations.tsv
//   COMPARE_TOOLS      bin/compare_tools.py      -> compare/{gene,class}_concordance.tsv, discordant_calls.tsv
// ANNOTATION (bottom) wires the tool modules and these processes; main.nf only needs to call it with the
// QC-pass genomes and qc_pass.tsv.
// ---------------------------------------------------------------------------------------------

include { AMRFINDER_UPDATE; AMRFINDER_ORGANISM } from './amrfinder'
include { CARD_DOWNLOAD; RGI_DB; RGI_MAIN }      from './rgi'
include { GENOMAD_DB; GENOMAD }                  from './genomad'
include { MGE_SEQUENCES; VCLUST; MGE_CLUSTER_SUMMARY } from './mge_clusters'
include { AMRRULES_DB; AMRRULES }                from './amrrules'
include { SPN_PBP_DB; SPN_PBP; COLLATE_SPN_PBP } from './spn_pbp'

// AMRFinderPlus database version of a database directory (DIR or DIR/latest)
def amrDbVersion(d) {
    def f = file("${d}/latest/version.txt")
    if (!f.exists()) { f = file("${d}/version.txt") }
    return f.exists() ? f.text.trim() : 'unknown'
}

// consecutive batches of size n (strict syntax has no List.collate)
def annotBatches(lst, n) {
    def k = Math.max(1, n as Integer)
    def nb = (lst.size() + k - 1).intdiv(k)
    return (0..<nb).collect { i -> lst.subList(i * k, Math.min((i + 1) * k, lst.size())) }
}

process COLLATE_AMRFINDER {
    tag "AMRFinderPlus"
    label 'process_single'
    publishDir "${params.outdir}/amrfinder", mode: params.publish_mode

    input:
    path tsvs,     stageAs: 'per_genome/*'
    path organism, stageAs: 'organism/org*.tsv'
    path versions, stageAs: 'versions/v*.txt'
    path samples
    path class_map
    path aliases
    path intrinsic
    path amrrules, stageAs: 'amrrules/*'   // [] or amrrules_interpreted.tsv + amrrules_coverage.tsv

    output:
    path 'amrfinder_hits.tsv',            emit: hits
    path 'amrfinder_presence.tsv',        emit: presence
    path 'amrfinder_class_presence.tsv',  emit: class_presence
    path 'amrfinder_genome_summary.tsv',  emit: summary
    path 'organism_used.tsv',             emit: organism
    path 'amrfinder_version.txt',         emit: version

    script:
    def ar = amrrules ? '--amrrules-interpreted amrrules/amrrules_interpreted.tsv --amrrules-coverage amrrules/amrrules_coverage.tsv' : ''
    """
    mkdir -p per_genome
    collate_amrfinder.py --per-genome per_genome --samples ${samples} --organism organism \\
        --version \$(ls versions/* | head -1) \\
        --class-map ${class_map} --aliases ${aliases} --intrinsic ${intrinsic} ${ar} --outdir .
    """

    stub:
    def ar = amrrules ? '--amrrules-interpreted amrrules/amrrules_interpreted.tsv --amrrules-coverage amrrules/amrrules_coverage.tsv' : ''
    """
    mkdir -p per_genome
    collate_amrfinder.py --per-genome per_genome --samples ${samples} --organism organism \\
        --version \$(ls versions/* | head -1) \\
        --class-map ${class_map} --aliases ${aliases} --intrinsic ${intrinsic} ${ar} --outdir .
    """
}

process COLLATE_RGI {
    tag "RGI"
    label 'process_single'
    publishDir "${params.outdir}/rgi", mode: params.publish_mode

    input:
    path txts,     stageAs: 'per_genome/*'
    path versions, stageAs: 'versions/v*.txt'
    path samples
    path db                // card_db/ from RGI_DB (card.json: model organisms + CARD version)
    path class_map
    path aliases
    path intrinsic

    output:
    path 'rgi_hits.tsv',            emit: hits
    path 'rgi_presence.tsv',        emit: presence
    path 'rgi_class_presence.tsv',  emit: class_presence
    path 'rgi_genome_summary.tsv',  emit: summary
    path 'rgi_filter_report.txt',   emit: report
    path 'rgi_version.txt',         emit: version

    script:
    def species = params.species ? "--species '${params.species}'" : ''
    """
    mkdir -p per_genome
    collate_rgi.py --per-genome per_genome --samples ${samples} --card-json ${db}/card.json \\
        --version \$(ls versions/* | head -1) ${species} \\
        --min-identity ${params.rgi_min_identity} --min-coverage ${params.rgi_min_coverage} \\
        --variant-genus '${params.rgi_variant_genus}' \\
        --class-map ${class_map} --aliases ${aliases} --intrinsic ${intrinsic} --outdir .
    """

    stub:
    def species = params.species ? "--species '${params.species}'" : ''
    """
    mkdir -p per_genome
    collate_rgi.py --per-genome per_genome --samples ${samples} --card-json ${db}/card.json \\
        --version \$(ls versions/* | head -1) ${species} \\
        --min-identity ${params.rgi_min_identity} --min-coverage ${params.rgi_min_coverage} \\
        --variant-genus '${params.rgi_variant_genus}' \\
        --class-map ${class_map} --aliases ${aliases} --intrinsic ${intrinsic} --outdir .
    """
}

process COLLATE_GENOMAD {
    tag "geNomad"
    label 'process_single'
    publishDir "${params.outdir}/genomad", mode: params.publish_mode

    input:
    path results,  stageAs: 'per_genome/*'
    path status,   stageAs: 'status/s*.tsv'
    path versions, stageAs: 'versions/v*.txt'
    path samples

    output:
    path 'genomad_elements.tsv',        emit: elements
    path 'genomad_genome_summary.tsv',  emit: summary
    path 'genomad_version.txt',         emit: version

    script:
    """
    mkdir -p per_genome
    collate_genomad.py --per-genome per_genome --status status --samples ${samples} \\
        --version \$(ls versions/* | head -1) --outdir .
    """

    stub:
    """
    mkdir -p per_genome
    collate_genomad.py --per-genome per_genome --status status --samples ${samples} \\
        --version \$(ls versions/* | head -1) --outdir .
    """
}

process AMR_LOCATIONS {
    tag "AMR on MGEs"
    label 'process_single'
    publishDir "${params.outdir}/mge_amr", mode: params.publish_mode

    input:
    path amrfinder_hits
    path rgi_hits          // rgi_hits.tsv or [] (RGI disabled)
    path elements
    path genomad_summary

    output:
    path 'amr_locations.tsv', emit: locations

    script:
    def rgi = rgi_hits ? "--rgi-hits ${rgi_hits}" : ''
    """
    amr_locations.py --amrfinder-hits ${amrfinder_hits} ${rgi} --elements ${elements} \\
        --genomad-summary ${genomad_summary} --out amr_locations.tsv
    """

    stub:
    def rgi = rgi_hits ? "--rgi-hits ${rgi_hits}" : ''
    """
    amr_locations.py --amrfinder-hits ${amrfinder_hits} ${rgi} --elements ${elements} \\
        --genomad-summary ${genomad_summary} --out amr_locations.tsv
    """
}

process COMPARE_TOOLS {
    tag "RGI vs AMRFinderPlus"
    label 'process_single'
    publishDir "${params.outdir}/compare", mode: params.publish_mode

    input:
    path amrfinder_hits
    path rgi_hits
    path amrfinder_presence
    path rgi_presence

    output:
    path 'gene_concordance.tsv',  emit: gene
    path 'class_concordance.tsv', emit: class_concordance
    path 'discordant_calls.tsv',  emit: discordant

    script:
    """
    compare_tools.py --amrfinder-hits ${amrfinder_hits} --rgi-hits ${rgi_hits} \\
        --amrfinder-presence ${amrfinder_presence} --rgi-presence ${rgi_presence} --outdir .
    """

    stub:
    """
    compare_tools.py --amrfinder-hits ${amrfinder_hits} --rgi-hits ${rgi_hits} \\
        --amrfinder-presence ${amrfinder_presence} --rgi-presence ${rgi_presence} --outdir .
    """
}

// ---------------------------------------------------------------------------------------------
// ANNOTATION: AMRFinderPlus, RGI and geNomad on QC-pass genomes, then collation.
//   take  ch_genomes  tuple(meta [id, species, skey], fna.gz) for every QC-pass genome
//         qc_pass     channel with qc/qc_pass.tsv (e.g. QC_SUMMARY.out.pass)
//   emit  CONTRACT tables (channels are empty for disabled tools)
// Params: run_amrfinder, amrfinder_db, amrfinder_plus, run_rgi, card_db, card_version, rgi_*, run_genomad,
//         genomad_db, genomad_splits, genomad_mode, annot_batch_size, species.
// ---------------------------------------------------------------------------------------------
workflow ANNOTATION {
    take:
    ch_genomes
    qc_pass

    main:
    def assets = "${moduleDir}/../assets"   // works from main.nf and from tests/
    ch_class_map = channel.value(file("${assets}/drug_class_map.tsv", checkIfExists: true))
    ch_aliases   = channel.value(file("${assets}/gene_aliases.tsv", checkIfExists: true))
    ch_intrinsic = channel.value(file("${assets}/intrinsic_genes.tsv", checkIfExists: true))
    ch_samples   = qc_pass.first()     // qc_pass is a channel holding qc/qc_pass.tsv

    // deterministic batches: per species, genomes sorted by accession => stable -resume hashes
    ch_batches = ch_genomes
        .map { m, f -> tuple(m.skey, m.species, m.id, f) }
        .toSortedList { a, b -> a[2] <=> b[2] }
        .flatMap()
        .map { sk, sp, _id, f -> tuple(sk, sp, f) }
        .groupTuple(by: [0, 1])
        .flatMap { sk, sp, fs ->
            def bl = annotBatches(fs, params.annot_batch_size)
            (0..<bl.size()).collect { i -> tuple([skey: sk, species: sp, batch: i], bl[i]) }
        }

    ch_amr_hits = channel.empty(); ch_amr_presence = channel.empty(); ch_amr_class = channel.empty()
    ch_amr_summary = channel.empty()
    ch_ar_summary = channel.empty(); ch_ar_markers = channel.empty(); ch_ar_coverage = channel.empty()
    ch_card_drugs = channel.empty()
    if (params.run_amrfinder) {
        if (params.amrfinder_db) {
            ch_amr_db = channel.value(file(params.amrfinder_db, checkIfExists: true))
        } else {
            AMRFINDER_UPDATE()
            ch_amr_db = AMRFINDER_UPDATE.out.db
        }
        AMRFINDER_ORGANISM(ch_batches, ch_amr_db)
        ch_amr_tsvs = AMRFINDER_ORGANISM.out.tsv.flatten().collect().ifEmpty([])
        ch_ar_files = channel.value([])
        if (params.run_amrrules) {
            // AMRrules (pinned) interprets every AMRFinderPlus call; its core/wildtype rules decide intrinsic calls
            AMRRULES_DB(ch_amr_db.map { d -> tuple(amrDbVersion(d), d) })
            AMRRULES(ch_amr_tsvs, AMRFINDER_ORGANISM.out.organism.collect(), AMRRULES_DB.out.pkg)
            ch_ar_files = AMRRULES.out.interpreted.mix(AMRRULES.out.coverage).collect()
            ch_ar_summary = AMRRULES.out.summary
            ch_ar_markers = AMRRULES.out.markers
            ch_ar_coverage = AMRRULES.out.coverage
            ch_card_drugs = AMRRULES.out.card_drugs
        }
        COLLATE_AMRFINDER(ch_amr_tsvs,
                          AMRFINDER_ORGANISM.out.organism.collect(),
                          AMRFINDER_ORGANISM.out.version.collect(),
                          ch_samples, ch_class_map, ch_aliases, ch_intrinsic, ch_ar_files)
        ch_amr_hits = COLLATE_AMRFINDER.out.hits
        ch_amr_presence = COLLATE_AMRFINDER.out.presence
        ch_amr_class = COLLATE_AMRFINDER.out.class_presence
        ch_amr_summary = COLLATE_AMRFINDER.out.summary
    }

    // CDC PBP beta-lactam MIC predictor: S. pneumoniae genomes only (the predictor is species-specific)
    ch_pbp_pred = channel.empty(); ch_pbp_calls = channel.empty()
    if (params.run_spn_pbp) {
        ch_spn_batches = ch_batches.filter { m, _fs -> m.species == 'Streptococcus pneumoniae' }
        SPN_PBP_DB(ch_spn_batches.first().map { _m, _fs -> 'Streptococcus pneumoniae' })
        ch_pbp_db = SPN_PBP_DB.out.db.first()
        SPN_PBP(ch_spn_batches, ch_pbp_db)
        COLLATE_SPN_PBP(SPN_PBP.out.json.flatten().collect().ifEmpty([]), SPN_PBP.out.status.collect(), ch_pbp_db)
        ch_pbp_pred = COLLATE_SPN_PBP.out.predictions
        ch_pbp_calls = COLLATE_SPN_PBP.out.calls
    }

    ch_rgi_hits = channel.empty(); ch_rgi_presence = channel.empty(); ch_rgi_class = channel.empty()
    ch_rgi_summary = channel.empty()
    if (params.run_rgi) {
        if (params.card_db) {
            ch_card = channel.value(file(params.card_db, checkIfExists: true))
        } else {
            CARD_DOWNLOAD()
            ch_card = CARD_DOWNLOAD.out.card
        }
        RGI_DB(ch_card)
        RGI_MAIN(ch_batches, RGI_DB.out.db)
        COLLATE_RGI(RGI_MAIN.out.txt.flatten().collect().ifEmpty([]),
                    RGI_MAIN.out.version.collect(),
                    ch_samples, RGI_DB.out.db, ch_class_map, ch_aliases, ch_intrinsic)
        ch_rgi_hits = COLLATE_RGI.out.hits
        ch_rgi_presence = COLLATE_RGI.out.presence
        ch_rgi_class = COLLATE_RGI.out.class_presence
        ch_rgi_summary = COLLATE_RGI.out.summary
    }

    ch_elements = channel.empty(); ch_gsummary = channel.empty(); ch_locations = channel.empty()
    ch_mge_clusters = channel.empty(); ch_mge_csummary = channel.empty(); ch_mge_bins = channel.empty()
    if (params.run_genomad) {
        if (params.genomad_db) {
            ch_gdb = channel.value(file(params.genomad_db, checkIfExists: true))
        } else {
            GENOMAD_DB()
            ch_gdb = GENOMAD_DB.out.db
        }
        GENOMAD(ch_batches, ch_gdb)
        COLLATE_GENOMAD(GENOMAD.out.results.flatten().collect().ifEmpty([]),
                        GENOMAD.out.status.collect(),
                        GENOMAD.out.version.collect(),
                        ch_samples)
        ch_elements = COLLATE_GENOMAD.out.elements
        ch_gsummary = COLLATE_GENOMAD.out.summary
        if (params.run_amrfinder) {
            AMR_LOCATIONS(ch_amr_hits, params.run_rgi ? ch_rgi_hits : channel.value([]), ch_elements, ch_gsummary)
            ch_locations = AMR_LOCATIONS.out.locations
        }
        if (params.run_mge_clusters) {
            // MGE clusters (vclust PTUs / vOTUs) and length-bin analysis (modules/mge_clusters.nf)
            MGE_SEQUENCES(GENOMAD.out.results.flatten().collect().ifEmpty([]), ch_elements)
            VCLUST(MGE_SEQUENCES.out.plasmid.mix(MGE_SEQUENCES.out.virus))
            MGE_CLUSTER_SUMMARY(ch_elements, ch_gsummary, MGE_SEQUENCES.out.ids,
                                VCLUST.out.clusters.map { _g, f -> f }.collect().ifEmpty([]),
                                params.run_amrfinder ? ch_locations : channel.value([]))
            ch_mge_clusters = MGE_CLUSTER_SUMMARY.out.clusters
            ch_mge_csummary = MGE_CLUSTER_SUMMARY.out.summary
            ch_mge_bins = MGE_CLUSTER_SUMMARY.out.length_bins
        }
    }

    ch_gene_conc = channel.empty(); ch_class_conc = channel.empty(); ch_discordant = channel.empty()
    if (params.run_amrfinder && params.run_rgi) {
        COMPARE_TOOLS(ch_amr_hits, ch_rgi_hits, ch_amr_presence, ch_rgi_presence)
        ch_gene_conc = COMPARE_TOOLS.out.gene
        ch_class_conc = COMPARE_TOOLS.out.class_concordance
        ch_discordant = COMPARE_TOOLS.out.discordant
    }

    emit:
    amrfinder_hits           = ch_amr_hits
    amrfinder_presence       = ch_amr_presence
    amrfinder_class_presence = ch_amr_class
    amrfinder_summary        = ch_amr_summary
    rgi_hits                 = ch_rgi_hits
    rgi_presence             = ch_rgi_presence
    rgi_class_presence       = ch_rgi_class
    rgi_summary              = ch_rgi_summary
    genomad_elements         = ch_elements
    genomad_summary          = ch_gsummary
    amr_locations            = ch_locations
    gene_concordance         = ch_gene_conc
    class_concordance        = ch_class_conc
    discordant_calls         = ch_discordant
    amrrules_summary         = ch_ar_summary
    amrrules_markers         = ch_ar_markers
    amrrules_coverage        = ch_ar_coverage
    card_drugs               = ch_card_drugs
    spn_pbp_predictions      = ch_pbp_pred
    spn_pbp_calls            = ch_pbp_calls
    mge_clusters             = ch_mge_clusters
    mge_cluster_summary      = ch_mge_csummary
    mge_length_bins          = ch_mge_bins
}

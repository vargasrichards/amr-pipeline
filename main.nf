#!/usr/bin/env nextflow
/*
 * bacterial-amr-genomes
 * NCBI assemblies (any species) -> resolve/download (corrected fetch_genomes.py) -> QC (CheckM2 + seqkit,
 * species-aware) -> in parallel:
 *     (a) nf-core/funcscan (ARG/AMP/BGC screening)
 *     (b) AMRFinderPlus --organism per species (point mutations funcscan does not call)
 *     (c) PopPUNK per species (reference DB or de novo) -> SKA2 alignment -> Gubbins per lineage
 */

include { FETCH_RESOLVE; FETCH_PREPARE; FETCH_DOWNLOAD; FETCH_MERGE; FETCH_METADATA } from './modules/fetch'
include { CHECKM2_DATABASE; CHECKM2_PREDICT; SEQKIT_STATS; QC_SUMMARY }               from './modules/qc'
include { AMRFINDER_UPDATE; AMRFINDER_ORGANISM }                                       from './modules/amrfinder'
include { FUNCSCAN }                                                                   from './modules/funcscan'
include { POPPUNK_ASSIGN; POPPUNK_DENOVO; MAKE_CLUSTERS }                              from './modules/poppunk'
include { SKA_ALIGN; GUBBINS }                                                         from './modules/gubbins'

// split a list into consecutive batches of size n (strict syntax has no List.collate)
def batches(lst, n) {
    def k = n as Integer
    def nb = (lst.size() + k - 1).intdiv(k)
    return (0..<nb).collect { i -> lst.subList(i * k, Math.min((i + 1) * k, lst.size())) }
}

// must match species_key() in bin/qc_summary.py
def speciesKey(s) {
    def k = (s ?: '').toString().replaceAll(/[^A-Za-z0-9]+/, '_').replaceAll(/^_+|_+$/, '')
    return k ?: 'unknown'
}

workflow {

    main:
    if (!params.accessions && !params.resolution) {
        error "Provide --accessions <list of GCA_/GCF_ accessions> or --resolution <existing resolution.tsv>"
    }
    def store     = file(params.genome_store ?: "${params.outdir}/genome_store").toAbsolutePath().toString()
    def seed_dirs = (params.seed_genome_dirs ?: '').toString().tokenize(',').collect { d -> file(d.trim()).toAbsolutePath().toString() }.join(',')

    // ---------------------------------------------------------------- 1. retrieval
    if (params.resolution) {
        ch_res = channel.value(file(params.resolution, checkIfExists: true))
    } else {
        FETCH_RESOLVE(file(params.accessions, checkIfExists: true))
        ch_res = FETCH_RESOLVE.out.resolution
    }

    FETCH_PREPARE(ch_res, store, seed_dirs)
    ch_shards = FETCH_PREPARE.out.summary
        .combine(channel.of(0..<(params.download_shards as Integer)))
        .map { tok, i -> tuple(tok, i, store) }
    FETCH_DOWNLOAD(ch_shards)
    FETCH_MERGE(ch_res, FETCH_PREPARE.out.seeded, store, FETCH_DOWNLOAD.out.log.collect())

    if (params.run_metadata) {
        FETCH_METADATA(ch_res)                            // runs alongside the downloads
        ch_meta = params.qc_use_metadata ? FETCH_METADATA.out.metadata : channel.value([])
    } else {
        ch_meta = channel.value([])
    }

    ch_genomes = FETCH_MERGE.out.manifest
        .splitCsv(header: true, sep: '\t')
        .filter { r -> r.fna_path }
        .map { r -> tuple(r.requested, file(r.fna_path, checkIfExists: true)) }

    // ---------------------------------------------------------------- 2. QC (batched, deterministic batches => -resume hits)
    if (params.checkm2_db) {
        ch_ck_db = channel.value(file(params.checkm2_db, checkIfExists: true))
    } else {
        CHECKM2_DATABASE()
        ch_ck_db = CHECKM2_DATABASE.out.db
    }
    ch_batches = ch_genomes
        .toSortedList { a, b -> a[0] <=> b[0] }
        .flatMap { lst -> batches(lst.collect { x -> x[1] }, params.qc_batch_size) }

    CHECKM2_PREDICT(ch_batches, ch_ck_db)
    SEQKIT_STATS(ch_batches)
    QC_SUMMARY(
        CHECKM2_PREDICT.out.report.collect(sort: true),
        SEQKIT_STATS.out.stats.collect(sort: true),
        FETCH_MERGE.out.manifest,
        ch_meta
    )

    ch_pass = QC_SUMMARY.out.pass
        .splitCsv(header: true, sep: '\t')
        .map { r -> tuple(r.sample, r.species, r.species_key) }
        .join(ch_genomes)
        .map { id, sp, sk, f -> tuple([id: id, species: sp, skey: sk], f) }

    // deterministic per-species ordering, reused by (b) and (c)
    ch_by_species = ch_pass
        .map { m, f -> tuple(m.skey, m.species, m.id, f) }
        .toSortedList { a, b -> a[2] <=> b[2] }
        .flatMap()
        .map { sk, sp, _id, f -> tuple(sk, sp, f) }
        .groupTuple(by: [0, 1])

    // ---------------------------------------------------------------- 3a. nf-core/funcscan
    ch_sheet = ch_pass
        .map { m, f -> "${m.id},${f.toAbsolutePath()}" }
        .collectFile(name: 'funcscan_samplesheet.csv', seed: 'sample,fasta', newLine: true, sort: true,
                     storeDir: "${params.outdir}/funcscan_run")
    if (params.run_funcscan) {
        FUNCSCAN(ch_sheet, file(params.funcscan_params, checkIfExists: true), file(params.funcscan_config, checkIfExists: true))
    }

    // ---------------------------------------------------------------- 3b. AMRFinderPlus --organism (per species batches)
    if (params.run_amrfinder_organism) {
        if (params.amrfinder_db) {
            ch_amr_db = channel.value(file(params.amrfinder_db, checkIfExists: true))
        } else {
            AMRFINDER_UPDATE()
            ch_amr_db = AMRFINDER_UPDATE.out.db
        }
        ch_amr_in = ch_by_species.flatMap { sk, sp, fs ->
            def bl = batches(fs, params.amrfinder_batch_size)
            (0..<bl.size()).collect { i -> tuple([skey: sk, species: sp, batch: i], bl[i]) }
        }
        AMRFINDER_ORGANISM(ch_amr_in, ch_amr_db)
        AMRFINDER_ORGANISM.out.tsv.flatten()
            .collectFile(name: 'amrfinder_organism_all.tsv', keepHeader: true, skip: 1, sort: true,
                         storeDir: "${params.outdir}/amrfinderplus_organism")
        AMRFINDER_ORGANISM.out.organism
            .collectFile(name: 'organism_used.tsv', sort: true, storeDir: "${params.outdir}/amrfinderplus_organism")
    }

    // ---------------------------------------------------------------- 3c. PopPUNK per species -> SKA2 -> Gubbins per lineage
    if (params.run_poppunk) {
        def dbmap = [:]
        if (params.poppunk_db_sheet) {
            file(params.poppunk_db_sheet, checkIfExists: true).splitCsv(header: true).each { r ->
                dbmap[speciesKey(r.species?.trim())] = r
            }
        }
        ch_species = ch_by_species
            .map { sk, sp, fs -> tuple([skey: sk, species: sp, n: fs.size()], fs) }
            .branch { m, _fs ->
                assign: dbmap.containsKey(m.skey)
                denovo: params.poppunk_denovo.toString() == 'true' && m.n >= (params.poppunk_denovo_min as Integer)
                none: true
            }
        ch_assign_in = ch_species.assign.map { m, fs ->
            def r = dbmap[m.skey]
            def ext = r.external_clusters?.trim() ? file(r.external_clusters.trim(), checkIfExists: true) : []
            tuple(m, fs, file(r.db.trim(), checkIfExists: true), ext)
        }
        ch_species.none.subscribe { m, _fs ->
            log.info "[poppunk] ${m.species} (n=${m.n}): no reference DB in poppunk_db_sheet and de novo not enabled/too few genomes -> not clustered"
        }
        POPPUNK_ASSIGN(ch_assign_in)
        POPPUNK_DENOVO(ch_species.denovo)

        ch_lin = POPPUNK_ASSIGN.out.lineages.mix(POPPUNK_DENOVO.out.lineages).map { _m, f -> f }.collect(sort: true)
        MAKE_CLUSTERS(ch_lin, QC_SUMMARY.out.summary)

        if (params.run_gubbins) {
            ch_clusters = MAKE_CLUSTERS.out.membership
                .splitCsv(header: true)
                .map { r -> tuple(r.sample, r.cluster, r.is_reference == '1') }
                .join(ch_pass.map { m, f -> tuple(m.id, m.species, f) })
                .map { s, c, isref, sp, f -> tuple(c, [s, f, isref, sp]) }
                .groupTuple()
                .map { c, items ->
                    def its = items.sort(false) { x -> x[0] }
                    def ref = its.find { x -> x[2] }[0]
                    tuple([id: c, species: its[0][3], n: its.size(), ref: ref], its.collect { x -> x[1] })
                }
            SKA_ALIGN(ch_clusters)
            GUBBINS(SKA_ALIGN.out.aln)
        }
    }

    onComplete:
        log.info """
        ---------------------------------------------------------------
        finished : ${workflow.success ? 'OK' : 'FAILED'}  (${workflow.duration})
        results  : ${file(params.outdir).toAbsolutePath()}
          fetch/fetch_summary.txt, fetch/download_failures.tsv
          qc/qc_report.txt, qc/qc_summary.tsv, qc/species_summary.tsv
          funcscan/ (nf-core/funcscan output), funcscan_run/funcscan.log
          amrfinderplus_organism/, lineages/cluster_summary.tsv, gubbins/<cluster>/
        ---------------------------------------------------------------
        """.stripIndent()
}

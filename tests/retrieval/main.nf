#!/usr/bin/env nextflow
/*
 * Retrieval + QC test workflow (Retrieval QC track).
 * DISCOVER -> FETCH_RESOLVE -> FETCH_PREPARE -> FETCH_DOWNLOAD -> FETCH_MERGE (+ FETCH_METADATA) -> GENOME_QC
 * The same wiring is what main.nf needs (integration track).
 *
 *   stub:  nextflow run tests/retrieval/main.nf -c tests/retrieval/nextflow.config -stub --outdir <dir>
 *   real QC on already-downloaded genomes (no DISCOVER/FETCH): add  --qc_only true --manifest <genome_manifest.tsv>
 *          [--candidates <candidates.tsv>] [--metadata <metadata.tsv>]
 * tests/retrieval/bin is a symlink to ../../bin so that the pipeline scripts are on the task PATH.
 */

include { DISCOVER }                                                                 from '../../modules/discover'
include { FETCH_RESOLVE; FETCH_PREPARE; FETCH_DOWNLOAD; FETCH_MERGE; FETCH_METADATA } from '../../modules/fetch'
include { GENOME_QC }                                                                from '../../modules/qc'

workflow {
    main:
    if (params.qc_only) {
        // QC of genomes that are already on disk (manifest from an earlier fetch)
        ch_manifest = channel.value(file(params.manifest, checkIfExists: true))
        ch_cand     = params.candidates ? channel.value(file(params.candidates, checkIfExists: true)) : channel.value([])
        ch_meta     = params.metadata ? channel.value(file(params.metadata, checkIfExists: true)) : channel.value([])
    } else {
        def store     = file(params.genome_store ?: "${params.outdir}/genome_store").toAbsolutePath().toString()
        def seed_dirs = (params.seed_genome_dirs ?: '').toString()
        if (params.species || params.taxon) {
            DISCOVER(params.species ?: params.taxon, channel.value([]))
            ch_acc  = DISCOVER.out.accessions
            ch_cand = DISCOVER.out.candidates
        } else {
            ch_acc  = channel.value(file(params.accessions, checkIfExists: true))
            ch_cand = channel.value([])
        }
        FETCH_RESOLVE(ch_acc)
        ch_res = FETCH_RESOLVE.out.resolution
        FETCH_PREPARE(ch_res, store, seed_dirs)
        ch_shards = FETCH_PREPARE.out.summary
            .combine(channel.of(0..<(params.download_shards as Integer)))
            .map { tok, i -> tuple(tok, i, store) }
        FETCH_DOWNLOAD(ch_shards)
        FETCH_MERGE(ch_res, FETCH_PREPARE.out.seeded, store, FETCH_DOWNLOAD.out.log.collect())
        FETCH_METADATA(ch_res)
        ch_manifest = FETCH_MERGE.out.manifest
        ch_meta     = FETCH_METADATA.out.metadata
    }

    ch_genomes = ch_manifest
        .splitCsv(header: true, sep: '\t')
        .filter { r -> r.fna_path }
        .map { r -> tuple(r.requested, file(r.fna_path, checkIfExists: true)) }

    GENOME_QC(ch_genomes, ch_manifest, ch_cand, ch_meta)
}

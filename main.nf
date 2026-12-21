#!/usr/bin/env nextflow
/*
 * bacterial-amr-genomes
 *
 *   --species 'Genus species' (or --taxon <taxid>)    --accessions <list>   (either)
 *        |                                                  |
 *   DISCOVER (NCBI Datasets + BV-BRC [+ AllTheBacteria],    |
 *             quality tiers, whole genomes by default)      |
 *        +----------------------> selected accessions <-----+
 *   FETCH_RESOLVE -> FETCH_PREPARE -> FETCH_DOWNLOAD x shards -> FETCH_MERGE        FETCH_METADATA (+ lab AST)
 *   GENOME_QC    : seqkit stats, species-relative length/GC, optional skani species check,
 *                  CheckM2 only where no CheckM is reported (checkm2_mode)
 *   ANNOTATION   : AMRFinderPlus (--organism auto) | RGI (CARD, adapted filters) | geNomad (MGEs)
 *                  -> collated CONTRACT tables, AMR-on-MGE locations, RGI vs AMRFinderPlus concordance
 *                  -> MGE clusters (vclust: plasmid PTUs, MIUViG vOTUs) + length-bin analysis
 *   REPORT       : figures + tables from the CONTRACT tables (assets/amrplots, R)
 *   optional     : nf-core/funcscan, PopPUNK -> SKA2 -> Gubbins,
 *                  PAN-GWES per species (Cuttlefish -> gfa_parser -> SpydrPick -> unitig_distance -> GWES plot)
 *
 * Every table this workflow publishes is defined in docs/CONTRACT.md.
 */

include { DISCOVER }                                                                   from './modules/discover'
include { ATB_QUERY; ATB_DOWNLOAD }                                                    from './modules/atb'
include { FETCH_RESOLVE; FETCH_PREPARE; FETCH_DOWNLOAD; FETCH_MERGE; FETCH_METADATA } from './modules/fetch'
include { GENOME_QC; skaniReference }                                                  from './modules/qc'
include { ANNOTATION }                                                                 from './modules/collate'
include { REPORT }                                                                     from './modules/report'
include { FUNCSCAN }                                                                   from './modules/funcscan'
include { POPPUNK_DB; POPPUNK_ASSIGN; POPPUNK_DENOVO; MAKE_CLUSTERS }                              from './modules/poppunk'
include { SKA_ALIGN; GUBBINS }                                                         from './modules/gubbins'
include { SKA_ALIGN as PHYLO_ALIGN }                                                   from './modules/gubbins'
include { PHYLO_SUBSAMPLE; CF2_BUILD; CLONALFRAME2; CF2_SUMMARY; PHYLOAMR_LIB; PHYLOAMR_TRAITS; PHYLOAMR
          COLLATE_PHYLO as COLLATE_TRANSITIONS; COLLATE_PHYLO as COLLATE_PHYLO_CLUSTERS
          COLLATE_PHYLO as COLLATE_CLUSTER_STATS; COLLATE_PHYLO as COLLATE_CF2_PARAMS
          BACTDATE; COLLATE_PHYLO as COLLATE_NODE_DATES; COLLATE_PHYLO as COLLATE_DATING
          COLLATE_PHYLO as COLLATE_SUPPORT; SKYGRID; COLLATE_PHYLO as COLLATE_NE
          TREE_STRUCTURE; COLLATE_PHYLO as COLLATE_STRUCTURE
          COLLATE_PHYLO as COLLATE_STRUCTURE_SUMMARY }                                  from './modules/phylo'
include { PANGWES_BUILD; CUTTLEFISH; GFA_PARSER; PANGWES_WEIGHTS; SPYDRPICK; UNITIG_DISTANCE; PANGWES_PLOT; PANGWES_PAIRS } from './modules/pangwes'

// must match species_key() in bin/qc_summary.py
def speciesKey(s) {
    def k = (s ?: '').toString().replaceAll(/[^A-Za-z0-9]+/, '_').replaceAll(/^_+|_+$/, '')
    return k ?: 'unknown'
}

// Input files and databases set in the params that this run would use but that do not exist: checked together
// before any work starts, so one failed launch lists every path to fix. Unset params are not listed (the pipeline
// downloads those databases or skips the step).
def missingInputs() {
    def inputs = [:]
    if (params.resolution) {
        inputs.resolution = params.resolution
    } else if (!params.species && !params.taxon) {
        inputs.accessions = params.accessions
    }
    inputs.skani_reference = skaniReference()
    if (params.checkm2_mode.toString() != 'none') inputs.checkm2_db = params.checkm2_db
    if (params.run_amrfinder) inputs.amrfinder_db = params.amrfinder_db
    if (params.run_rgi)       inputs.card_db      = params.card_db
    if (params.run_genomad)   inputs.genomad_db   = params.genomad_db
    if (params.run_poppunk) {
        inputs.poppunk_db_sheet     = params.poppunk_db_sheet
        inputs.poppunk_db_catalogue = params.poppunk_db_catalogue
    }
    if (params.run_funcscan) {
        inputs.funcscan_params = params.funcscan_params
        inputs.funcscan_config = params.funcscan_config
    }
    return inputs.findAll { _k, v -> v && !file(v.toString()).exists() }
}

workflow {

    main:
    if (!params.species && !params.taxon && !params.accessions && !params.resolution) {
        error "Provide --species 'Genus species' (or --taxon <taxid>), or --accessions <file>, or --resolution <resolution.tsv>"
    }
    if (!(params.checkm2_mode in ['missing', 'all', 'none'])) {
        error "--checkm2_mode must be missing, all or none (got '${params.checkm2_mode}')"
    }
    if (!(params.mge_cluster_mode in ['align', 'kmer'])) {
        error "--mge_cluster_mode must be align or kmer (got '${params.mge_cluster_mode}')"
    }
    if (!(params.pangwes_weights in ['auto', 'poppunk', 'spydrpick', 'none'])) {
        error "--pangwes_weights must be auto, poppunk, spydrpick or none (got '${params.pangwes_weights}')"
    }
    def use_atb = params.sources.toString().tokenize(',')*.trim().contains('atb')
    if (use_atb && !params.species) {
        error "--sources with atb needs --species (atb-cli queries AllTheBacteria by species name)"
    }
    if (params.run_phylo && !params.run_poppunk) {
        error "--run_phylo true needs --run_poppunk true (the phylogenies are built per PopPUNK lineage cluster)"
    }
    if (params.run_pangwes && params.pangwes_weights == 'poppunk' && !params.run_poppunk) {
        error "--pangwes_weights poppunk needs --run_poppunk true (lineages are the weights)"
    }
    if (params.run_pangwes && ((params.pangwes_k as Integer) % 2 == 0 || (params.pangwes_k as Integer) > 127)) {
        error "--pangwes_k must be odd and <= 127 (got ${params.pangwes_k})"
    }
    def missing = missingInputs()
    if (missing) {
        error "Input paths that do not exist (${missing.size()}):\n" +
            missing.collect { k, v -> "  --${k}  ${v}" }.join('\n') +
            "\nCorrect them in the params file or put the files there. For *_db, removing the line makes the pipeline" +
            " download the database; for skani_reference it selects the bundled reference ('auto', S. pneumoniae only)."
    }
    def store     = file(params.genome_store ?: "${params.outdir}/genome_store").toAbsolutePath().toString()
    def seed_dirs = (params.seed_genome_dirs ?: '').toString().tokenize(',').collect { d -> file(d.trim()).toAbsolutePath().toString() }.join(',')

    // ---------------------------------------------------------------- 1. discovery (species mode) or accession list
    if (params.resolution) {
        ch_res  = channel.value(file(params.resolution, checkIfExists: true))
        ch_cand = channel.value([])
    } else {
        if (params.species || params.taxon) {
            // AllTheBacteria (optional): atb-cli metadata query; ATB assemblies are tiered with the NCBI ones
            if (use_atb) {
                ATB_QUERY(params.species)
                ch_atb = ATB_QUERY.out.table
            } else {
                ch_atb = channel.value([])
            }
            DISCOVER(params.species ?: params.taxon.toString(), ch_atb)
            ch_acc  = DISCOVER.out.accessions
            ch_cand = DISCOVER.out.candidates
        } else {
            ch_acc  = channel.value(file(params.accessions, checkIfExists: true))
            ch_cand = channel.value([])
        }
        FETCH_RESOLVE(ch_acc)
        ch_res = FETCH_RESOLVE.out.resolution
    }

    // ---------------------------------------------------------------- 2. download (sharded, resumable store) + metadata
    FETCH_PREPARE(ch_res, store, seed_dirs)
    ch_shards = FETCH_PREPARE.out.summary
        .combine(channel.of(0..<(params.download_shards as Integer)))
        .map { tok, i -> tuple(tok, i, store) }
    FETCH_DOWNLOAD(ch_shards)
    FETCH_MERGE(ch_res, FETCH_PREPARE.out.seeded, store, FETCH_DOWNLOAD.out.log.collect())

    ch_manifest = FETCH_MERGE.out.manifest
    ch_meta_atb = channel.empty()
    if (use_atb && !params.resolution) {
        // selected AllTheBacteria assemblies -> the same genome store; their rows join the NCBI manifest/metadata
        ATB_DOWNLOAD(DISCOVER.out.atb_selected, ch_atb, store)
        ch_manifest = FETCH_MERGE.out.manifest.mix(ATB_DOWNLOAD.out.manifest)
            .collectFile(name: 'genome_manifest.tsv', keepHeader: true, sort: { f -> f.name })
            .first()
        ch_meta_atb = ATB_DOWNLOAD.out.metadata
    }

    if (params.run_metadata) {
        FETCH_METADATA(ch_res)                                   // runs alongside the downloads
        ch_meta  = use_atb && !params.resolution
            ? FETCH_METADATA.out.metadata.mix(ch_meta_atb)
                .collectFile(name: 'metadata.tsv', keepHeader: true, sort: { f -> f.name }).first()
            : FETCH_METADATA.out.metadata
        ch_pheno = FETCH_METADATA.out.phenotypes_collapsed
        ch_ast   = FETCH_METADATA.out.phenotypes            // record-level BV-BRC AST incl. lab MICs
    } else {
        ch_meta  = channel.value([])
        ch_pheno = channel.empty()
        ch_ast   = channel.empty()
    }

    ch_genomes = ch_manifest
        .splitCsv(header: true, sep: '\t')
        .filter { r -> r.fna_path }
        .map { r -> tuple(r.requested, file(r.fna_path, checkIfExists: true)) }

    // ---------------------------------------------------------------- 3. fast QC
    GENOME_QC(ch_genomes, ch_manifest, ch_cand, ch_meta)

    ch_pass = GENOME_QC.out.pass
        .splitCsv(header: true, sep: '\t')
        .map { r -> tuple(r.sample, r.species, r.species_key) }
        .join(ch_genomes)
        .map { id, sp, sk, f -> tuple([id: id, species: sp, skey: sk], f) }

    // ---------------------------------------------------------------- 4. AMRFinderPlus + RGI + geNomad + collation
    ANNOTATION(ch_pass, GENOME_QC.out.pass)

    // ---------------------------------------------------------------- optional: nf-core/funcscan
    if (params.run_funcscan) {
        ch_sheet = ch_pass
            .map { m, f -> "${m.id},${f.toAbsolutePath()}" }
            .collectFile(name: 'funcscan_samplesheet.csv', seed: 'sample,fasta', newLine: true, sort: true,
                         storeDir: "${params.outdir}/funcscan_run")
        FUNCSCAN(ch_sheet, file(params.funcscan_params, checkIfExists: true), file(params.funcscan_config, checkIfExists: true))
    }

    ch_lineage_tables = channel.empty()   // lineages/{sample_lineages,cluster_summary}.tsv for REPORT
    ch_gubbins_tables = channel.empty()   // gubbins/<cluster>/<cluster>.{per_branch_statistics.csv,recombination_predictions.gff}
    ch_lineage_samples = channel.empty()  // lineages/sample_lineages.tsv alone (PAN-GWES sample weights)

    // ---------------------------------------------------------------- optional: PopPUNK per species -> SKA2 -> Gubbins per lineage
    if (params.run_poppunk) {
        ch_by_species = ch_pass
            .map { m, f -> tuple(m.skey, m.species, m.id, f) }
            .toSortedList { a, b -> a[2] <=> b[2] }
            .flatMap()
            .map { sk, sp, _id, f -> tuple(sk, sp, f) }
            .groupTuple(by: [0, 1])
        // reference DBs: poppunk_db_sheet rows (user-supplied paths) take precedence; otherwise, with
        // poppunk_auto_db, the published database from assets/poppunk_db_catalogue.tsv is provisioned (POPPUNK_DB)
        def dbmap = [:]
        if (params.poppunk_db_sheet) {
            file(params.poppunk_db_sheet, checkIfExists: true).splitCsv(header: true).each { r ->
                dbmap[speciesKey(r.species?.trim())] = r
            }
        }
        def catalogue = file(params.poppunk_db_catalogue, checkIfExists: true)
        def automap = [:]
        if (params.poppunk_auto_db.toString() == 'true') {
            catalogue.splitCsv(header: true, sep: '\t').each { r ->
                def k = speciesKey(r.species)
                if ((r.status ?: '200') == '200' && !dbmap.containsKey(k) && !automap.containsKey(k)) automap[k] = r.species
            }
        }
        ch_species = ch_by_species
            .map { sk, sp, fs -> tuple([skey: sk, species: sp, n: fs.size()], fs) }
            .branch { m, _fs ->
                sheet: dbmap.containsKey(m.skey)
                auto: automap.containsKey(m.skey)
                denovo: params.poppunk_denovo.toString() == 'true' && m.n >= (params.poppunk_denovo_min as Integer)
                none: true
            }
        ch_sheet_in = ch_species.sheet.map { m, fs ->
            def r = dbmap[m.skey]
            def ext = r.external_clusters?.trim() ? file(r.external_clusters.trim(), checkIfExists: true) : []
            tuple(m, fs, file(r.db.trim(), checkIfExists: true), ext)
        }
        POPPUNK_DB(ch_species.auto.map { m, _fs -> tuple([skey: m.skey, species: automap[m.skey]], catalogue) })
        ch_auto_in = ch_species.auto
            .map { m, fs -> tuple(m.skey, m, fs) }
            .join(POPPUNK_DB.out.db.map { dm, db, ext -> tuple(dm.skey, db, ext.size() > 0 ? ext : []) })
            .map { _sk, m, fs, db, ext -> tuple(m, fs, db, ext) }
        ch_assign_in = ch_sheet_in.mix(ch_auto_in)
        ch_species.none.subscribe { m, _fs ->
            log.info "[poppunk] ${m.species} (n=${m.n}): no reference DB (poppunk_db_sheet or published catalogue) and de novo not enabled/too few genomes -> not clustered"
        }
        POPPUNK_ASSIGN(ch_assign_in)
        POPPUNK_DENOVO(ch_species.denovo)

        ch_lin = POPPUNK_ASSIGN.out.lineages.mix(POPPUNK_DENOVO.out.lineages).map { _m, f -> f }.collect(sort: true)
        MAKE_CLUSTERS(ch_lin, GENOME_QC.out.summary)
        ch_lineage_tables = MAKE_CLUSTERS.out.samples.mix(MAKE_CLUSTERS.out.summary)
        ch_lineage_samples = MAKE_CLUSTERS.out.samples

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
            ch_gubbins_tables = GUBBINS.out.stats.mix(GUBBINS.out.gff).map { _m, f -> f }
        }

        // ------------------------------------------------------------ optional: ClonalFrame2 + phyloAMR per cluster
        if (params.run_phylo) {
            PHYLO_SUBSAMPLE(MAKE_CLUSTERS.out.membership, ch_cand)
            ch_phylo_clusters = PHYLO_SUBSAMPLE.out.membership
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
            PHYLO_ALIGN(ch_phylo_clusters)
            CF2_BUILD(params.clonalframe_version)
            CLONALFRAME2(PHYLO_ALIGN.out.aln, CF2_BUILD.out.tools)
            CF2_SUMMARY(CLONALFRAME2.out.json)
            PHYLOAMR_LIB()
            // the tables genotype_states() + resistance_calls() read (docs/MARKERS.md), staged like REPORT's
            ch_phylo_tables = channel.empty()
                .mix(GENOME_QC.out.summary, ch_pheno,
                     ANNOTATION.out.amrfinder_hits, ANNOTATION.out.amrfinder_presence,
                     ANNOTATION.out.amrfinder_class_presence,
                     ANNOTATION.out.rgi_hits, ANNOTATION.out.rgi_presence, ANNOTATION.out.rgi_class_presence,
                     ANNOTATION.out.amrrules_markers, ANNOTATION.out.card_drugs, ANNOTATION.out.spn_pbp_calls)
                .collect()
            PHYLOAMR_TRAITS(ch_phylo_tables, file("${projectDir}/assets/amrplots", checkIfExists: true))
            PHYLOAMR(CF2_SUMMARY.out.tree, PHYLOAMR_TRAITS.out.traits, PHYLOAMR_LIB.out.lib)
            COLLATE_TRANSITIONS(PHYLOAMR.out.transitions.collect(sort: true), 'phyloamr_transitions.tsv')
            COLLATE_PHYLO_CLUSTERS(PHYLOAMR.out.clusters.collect(sort: true), 'phyloamr_clusters.tsv')
            COLLATE_CLUSTER_STATS(PHYLOAMR.out.cluster_stats.collect(sort: true), 'phyloamr_cluster_stats.tsv')
            COLLATE_CF2_PARAMS(CF2_SUMMARY.out.params.collect(sort: true), 'cf2_params.tsv')
            COLLATE_SUPPORT(CF2_SUMMARY.out.support.collect(sort: true), 'node_support.tsv')
            // BactDating: the same trees on a calendar-time axis, with a credible interval per node
            ch_dated = channel.empty()
            if (params.run_dating) {
                BACTDATE(CF2_SUMMARY.out.tree.join(PHYLO_ALIGN.out.aln), ch_meta.filter { f -> f }.first(),
                         PHYLOAMR_LIB.out.lib)
                COLLATE_NODE_DATES(BACTDATE.out.nodes.map { _m, f -> f }.collect(sort: true), 'node_dates.tsv')
                COLLATE_DATING(BACTDATE.out.params.collect(sort: true), 'dating.tsv')
                ch_dated = BACTDATE.out.tree.map { _m, t -> t }
                    .mix(COLLATE_NODE_DATES.out.table, COLLATE_DATING.out.table)
                // mlesky: Ne through time for each lineage, off the same dated tree
                if (params.run_ne) {
                    SKYGRID(BACTDATE.out.tree.join(BACTDATE.out.nodes), PHYLOAMR_LIB.out.lib)
                    COLLATE_NE(SKYGRID.out.ne.collect(sort: true), 'ne.tsv')
                    ch_dated = ch_dated.mix(COLLATE_NE.out.table)
                }
                // treestructure + cod: population structure within each lineage, off the same dated tree
                if (params.run_structure) {
                    TREE_STRUCTURE(BACTDATE.out.tree, PHYLOAMR_LIB.out.lib)
                    COLLATE_STRUCTURE(TREE_STRUCTURE.out.structure.collect(sort: true), 'structure.tsv')
                    COLLATE_STRUCTURE_SUMMARY(TREE_STRUCTURE.out.summary.collect(sort: true),
                                              'structure_summary.tsv')
                    ch_dated = ch_dated.mix(COLLATE_STRUCTURE.out.table,
                                            COLLATE_STRUCTURE_SUMMARY.out.table)
                }
            }
            // the medoid trees travel to the report too (lineage_dynamics tree panel, assets/amrplots/R/tree.R)
            ch_phylo_out = CF2_SUMMARY.out.tree.map { _m, t -> t }.mix(ch_dated, COLLATE_TRANSITIONS.out.table,
                COLLATE_PHYLO_CLUSTERS.out.table,
                COLLATE_CLUSTER_STATS.out.table, COLLATE_CF2_PARAMS.out.table, COLLATE_SUPPORT.out.table,
                PHYLOAMR_TRAITS.out.summary, PHYLOAMR_TRAITS.out.traits)
        }
    }

    ch_phylo_tables_out = (params.run_poppunk && params.run_phylo) ? ch_phylo_out : channel.empty()

    // ---------------------------------------------------------------- optional: PAN-GWES per species (modules/pangwes.nf)
    if (params.run_pangwes) {
        def k = params.pangwes_k as Integer
        ch_pg = ch_pass
            .map { m, f -> tuple(m.skey, m.species, m.id, f) }
            .toSortedList { a, b -> a[2] <=> b[2] }
            .flatMap()
            .map { sk, sp, _id, f -> tuple(sk, sp, f) }
            .groupTuple(by: [0, 1])
            .map { sk, sp, fs -> tuple([skey: sk, species: sp, n: fs.size(), stem: "${sk}_k${k}".toString()], fs) }
            .branch { m, _fs ->
                run: m.n >= (params.pangwes_min_genomes as Integer)
                skip: true
            }
        ch_pg.skip.subscribe { m, _fs ->
            log.info "[pangwes] ${m.species} (n=${m.n}): fewer than pangwes_min_genomes=${params.pangwes_min_genomes} QC-pass genomes -> not run"
        }
        PANGWES_BUILD(params.pangwes_version)
        CUTTLEFISH(ch_pg.run)
        GFA_PARSER(CUTTLEFISH.out.gfa.combine(PANGWES_BUILD.out.tools))

        // SpydrPick sample weights: 1 / PopPUNK lineage size, or SpydrPick's own reweighting ([] = no file)
        def wmode = params.pangwes_weights == 'auto' ? (params.run_poppunk ? 'poppunk' : 'spydrpick') : params.pangwes_weights
        if (wmode == 'poppunk') {
            PANGWES_WEIGHTS(GFA_PARSER.out.samples.combine(ch_lineage_samples))
            ch_weights = PANGWES_WEIGHTS.out.weights
        } else {
            ch_weights = GFA_PARSER.out.samples.map { m, _s -> tuple(m, []) }
        }
        SPYDRPICK(GFA_PARSER.out.fasta
            .map { m, fa -> tuple(m.skey, m, fa) }
            .join(ch_weights.map { m, w -> tuple(m.skey, w) })
            .map { _sk, m, fa, w -> tuple(m, fa, w) })

        UNITIG_DISTANCE(GFA_PARSER.out.graph
            .map { m, u, p, pd -> tuple(m.skey, m, u, p, pd) }
            .join(SPYDRPICK.out.couplings.map { m, c -> tuple(m.skey, c) })
            .map { _sk, m, u, p, pd, c -> tuple(m, u, p, pd, c) }
            .combine(PANGWES_BUILD.out.tools))

        PANGWES_PLOT(UNITIG_DISTANCE.out.distances.combine(PANGWES_BUILD.out.tools))
        PANGWES_PAIRS(UNITIG_DISTANCE.out.distances
            .map { m, ud -> tuple(m.skey, m, ud) }
            .join(GFA_PARSER.out.graph.map { m, u, _p, _pd -> tuple(m.skey, u) })
            .map { _sk, m, ud, u -> tuple(m, ud, u) })
    }

    // ---------------------------------------------------------------- 5. report (after the optional PopPUNK / Gubbins branches, whose tables it plots)
    if (params.run_report) {
        ch_tables = channel.empty()
            .mix(ch_cand.filter { f -> f }, GENOME_QC.out.summary, ch_meta.filter { f -> f }, ch_pheno,
                 ANNOTATION.out.amrfinder_hits, ANNOTATION.out.amrfinder_presence,
                 ANNOTATION.out.amrfinder_class_presence, ANNOTATION.out.amrfinder_summary,
                 ANNOTATION.out.rgi_hits, ANNOTATION.out.rgi_presence,
                 ANNOTATION.out.rgi_class_presence, ANNOTATION.out.rgi_summary,
                 ANNOTATION.out.genomad_elements, ANNOTATION.out.genomad_summary,
                 ANNOTATION.out.amr_locations,
                 ANNOTATION.out.gene_concordance, ANNOTATION.out.class_concordance, ANNOTATION.out.discordant_calls,
                 ch_ast, ANNOTATION.out.amrrules_markers, ANNOTATION.out.amrrules_coverage,
                 ANNOTATION.out.amrrules_summary, ANNOTATION.out.card_drugs,
                 ANNOTATION.out.spn_pbp_predictions, ANNOTATION.out.spn_pbp_calls,
                 ANNOTATION.out.mge_clusters, ANNOTATION.out.mge_cluster_summary, ANNOTATION.out.mge_length_bins,
                 ch_lineage_tables, ch_gubbins_tables, ch_phylo_tables_out)
            .collect()
        REPORT(ch_tables, file("${projectDir}/assets/amrplots", checkIfExists: true))
    }

    onComplete:
        log.info """
        ---------------------------------------------------------------
        finished : ${workflow.success ? 'OK' : 'FAILED'}  (${workflow.duration})
        results  : ${file(params.outdir).toAbsolutePath()}   (schemas: docs/CONTRACT.md)
          discover/candidates.tsv, discover_summary.txt   fetch/fetch_summary.txt
          qc/qc_summary.tsv, qc_report.txt                metadata/metadata.tsv, phenotypes_collapsed.tsv
          amrfinder/ rgi/ genomad/ mge_amr/ mge_clusters/ compare/      report/report_index.md, report/figures/
          (optional) poppunk/ lineages/ gubbins/ pangwes/<species_key>/
        ---------------------------------------------------------------
        """.stripIndent()
}

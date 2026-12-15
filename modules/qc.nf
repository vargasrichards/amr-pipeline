// ---------------------------------------------------------------------------------------------
// Fast, species-agnostic post-download QC (docs/CONTRACT.md, qc/):
//   seqkit stats (length, contigs, N50, GC, N fraction)            every genome, batched
//   skani dist vs params.skani_reference (species check)           optional, batched
//   CheckM2                                                         only genomes selected by params.checkm2_mode
//                                                                   (missing = no reported CheckM | all | none)
//   QC_SUMMARY merges reported CheckM (candidates.tsv / metadata.tsv) with CheckM2 and writes qc_summary.tsv.
// Batches of params.qc_batch_size genomes (sorted by sample) keep scheduler load low and -resume stable.
// GENOME_QC (bottom) wires everything; main.nf only needs to call it.
// ---------------------------------------------------------------------------------------------

// consecutive batches of size n (strict syntax has no List.collate)
def qcBatches(lst, n) {
    def k = Math.max(1, n as Integer)
    def nb = (lst.size() + k - 1).intdiv(k)
    return (0..<nb).collect { i -> lst.subList(i * k, Math.min((i + 1) * k, lst.size())) }
}

// species reference for skani: params.skani_reference, where 'auto' (the default) is the copy bundled with the
// pipeline when params.species has one, and otherwise null (no skani check). null | false | 'none' switch it off.
def skaniReference() {
    def ref = (params.skani_reference ?: 'none').toString().trim()
    if (ref == 'none') return null
    if (ref != 'auto') return ref
    def bundled = ['streptococcus pneumoniae': 'GCF_001457635.1.fna.gz']     // type strain NCTC 7465
    def name = bundled[(params.species ?: '').toString().trim().toLowerCase()]
    return name ? "${projectDir}/tests/data/reference/${name}".toString() : null
}

process QC_CHECKM2_TODO {
    tag "checkm2_mode=${params.checkm2_mode}"
    label 'process_single'

    input:
    path manifest
    path candidates     // discover/candidates.tsv or [] (accession mode)
    path metadata       // metadata/metadata.tsv or []

    output:
    path 'checkm2_todo.txt', emit: todo

    script:
    def cand = candidates ? "--candidates ${candidates}" : ''
    def meta = metadata ? "--metadata ${metadata}" : ''
    """
    qc_summary.py --manifest ${manifest} ${cand} ${meta} \\
        --checkm2-mode ${params.checkm2_mode} --write-checkm2-todo checkm2_todo.txt
    """

    stub:
    def cand = candidates ? "--candidates ${candidates}" : ''
    def meta = metadata ? "--metadata ${metadata}" : ''
    """
    qc_summary.py --manifest ${manifest} ${cand} ${meta} \\
        --checkm2-mode ${params.checkm2_mode} --write-checkm2-todo checkm2_todo.txt
    """
}

process CHECKM2_DATABASE {
    tag "CheckM2 DIAMOND db"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

    input:
    val trigger         // first sample that needs CheckM2: the ~3 GB download only happens when one does

    output:
    path 'checkm2_db/**/*.dmnd', emit: db

    script:
    """
    checkm2 database --download --path checkm2_db
    """

    stub:
    """
    mkdir -p checkm2_db/CheckM2_database && touch checkm2_db/CheckM2_database/uniref100.KO.1.dmnd
    """
}

process CHECKM2_PREDICT {
    tag "${[genomes].flatten().size()} genomes"
    label 'process_medium'

    input:
    path genomes, stageAs: 'genomes/*'
    path db

    output:
    path 'quality_report.tsv', emit: report

    script:
    """
    checkm2 predict \\
        --threads ${task.cpus} \\
        --input genomes \\
        -x .fna.gz \\
        --output-directory checkm2_out \\
        --database_path ${db} \\
        --remove_intermediates \\
        ${params.checkm2_lowmem ? '--lowmem' : ''} \\
        --force
    cp checkm2_out/quality_report.tsv quality_report.tsv
    """

    stub:
    """
    printf 'Name\\tCompleteness\\tContamination\\tCompleteness_Model_Used\\n' > quality_report.tsv
    for f in genomes/*.fna.gz; do n=\$(basename \$f .fna.gz); printf '%s\\t99.5\\t0.8\\tNeural Network (Specific Model)\\n' "\$n"; done >> quality_report.tsv
    """
}

process SEQKIT_STATS {
    tag "${[genomes].flatten().size()} genomes"
    label 'process_low'

    input:
    path genomes, stageAs: 'genomes/*'

    output:
    path 'seqkit_stats.tsv', emit: stats

    script:
    // -a adds N50 and sum_n (number of N bases) used for n_fraction
    """
    seqkit stats -a -T -j ${task.cpus} genomes/* > seqkit_stats.tsv
    """

    stub:
    """
    printf 'file\\tformat\\ttype\\tnum_seqs\\tsum_len\\tN50\\tGC(%%)\\tsum_n\\n' > seqkit_stats.tsv
    for f in genomes/*; do printf '%s\\tFASTA\\tDNA\\t42\\t2100000\\t95000\\t39.7\\t0\\n' "\$f"; done >> seqkit_stats.tsv
    """
}

process SKANI_DIST {
    tag "${[genomes].flatten().size()} genomes vs ${reference.name}"
    label 'process_low'

    input:
    path genomes, stageAs: 'genomes/*'
    path reference

    output:
    path 'skani_dist.tsv', emit: tsv

    script:
    // skani reports only pairs above ~80% ANI; genomes without a line fail skani_species in QC_SUMMARY
    """
    ls genomes/* > query_list.txt
    skani dist -t ${task.cpus} -r ${reference} --ql query_list.txt -o skani_dist.tsv
    """

    stub:
    """
    printf 'Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\tRef_name\\tQuery_name\\n' > skani_dist.tsv
    for f in genomes/*; do printf '%s\\t%s\\t98.9\\t90.1\\t91.2\\tref\\tquery\\n' "${reference}" "\$f"; done >> skani_dist.tsv
    """
}

process QC_SUMMARY {
    tag "QC calls"
    label 'process_single'
    cache 'deep'
    publishDir "${params.outdir}/qc", mode: params.publish_mode

    input:
    path reports,    stageAs: 'checkm2/report_*.tsv'   // [] when CheckM2 did not run
    path stats,      stageAs: 'seqkit/stats_*.tsv'
    path skani,      stageAs: 'skani/skani_*.tsv'      // [] without a skani reference
    path manifest
    path candidates                                    // [] in accession mode
    path metadata                                      // [] without FETCH_METADATA

    output:
    path 'qc_summary.tsv',      emit: summary
    path 'qc_pass.tsv',         emit: pass
    path 'species_summary.tsv', emit: species
    path 'qc_report.txt',       emit: report

    script:
    def cand = candidates ? "--candidates ${candidates}" : ''
    def meta = metadata ? "--metadata ${metadata}" : ''
    def ref  = skaniReference()
    def sref = ref ? "--skani-ref ${file(ref).name}" : ''
    def tsp  = params.species ? "--target-species '${params.species}'" : ''
    def inc  = params.include_species ? "--include-species '${params.include_species}'" : ''
    def exc  = params.exclude_species ? "--exclude-species '${params.exclude_species}'" : ''
    def atyp = params.allow_atypical.toString() == 'true' ? '--allow-atypical' : ''
    def amc  = params.allow_missing_checkm.toString() == 'true' ? '--allow-missing-checkm' : ''
    """
    qc_summary.py \\
        --manifest ${manifest} ${cand} ${meta} \\
        --seqkit seqkit/*.tsv \\
        --checkm2 \$(ls checkm2/*.tsv 2>/dev/null || true) \\
        --skani \$(ls skani/*.tsv 2>/dev/null || true) ${sref} \\
        --checkm2-mode ${params.checkm2_mode} \\
        --min-completeness ${params.min_completeness} --max-contamination ${params.max_contamination} \\
        --max-contigs ${params.max_contigs} --min-n50 ${params.min_n50} \\
        --high-min-completeness ${params.high_min_completeness} --high-max-contamination ${params.high_max_contamination} \\
        --high-max-contigs ${params.high_max_contigs} \\
        --length-tolerance ${params.length_tolerance} --gc-tolerance ${params.gc_tolerance} \\
        --max-n-fraction ${params.max_n_fraction} \\
        --skani-min-ani ${params.skani_min_ani} --skani-min-af ${params.skani_min_af} \\
        --min-species-n ${params.min_species_n_length} \\
        --fail-ani-mismatch ${params.fail_ani_mismatch} ${atyp} ${amc} ${tsp} ${inc} ${exc}
    """

    stub:
    def cand = candidates ? "--candidates ${candidates}" : ''
    def meta = metadata ? "--metadata ${metadata}" : ''
    def ref  = skaniReference()
    def sref = ref ? "--skani-ref ${file(ref).name}" : ''
    """
    qc_summary.py --manifest ${manifest} ${cand} ${meta} --seqkit seqkit/*.tsv \\
        --checkm2 \$(ls checkm2/*.tsv 2>/dev/null || true) --skani \$(ls skani/*.tsv 2>/dev/null || true) ${sref} \\
        --checkm2-mode ${params.checkm2_mode} --min-species-n ${params.min_species_n_length} --allow-no-pass
    """
}

// ---------------------------------------------------------------------------------------------
// GENOME_QC: the whole fast-QC path.
//   take:  genomes    queue channel  tuple(sample, fna.gz)       (rows of genome_manifest.tsv with fna_path)
//          manifest   value channel  fetch/genome_manifest.tsv
//          candidates value channel  discover/candidates.tsv, or channel.value([]) in accession mode
//          metadata   value channel  metadata/metadata.tsv,   or channel.value([])
//   emit:  summary, pass, species, report  (qc/ files, docs/CONTRACT.md)
// ---------------------------------------------------------------------------------------------
workflow GENOME_QC {
    take:
    genomes
    manifest
    candidates
    metadata

    main:
    ch_batches = genomes
        .toSortedList { a, b -> a[0] <=> b[0] }
        .flatMap { lst -> qcBatches(lst.collect { x -> x[1] }, params.qc_batch_size) }

    SEQKIT_STATS(ch_batches)

    def skani_ref = skaniReference()
    if (skani_ref) {
        SKANI_DIST(ch_batches, channel.value(file(skani_ref, checkIfExists: true)))
        ch_skani = SKANI_DIST.out.tsv.collect(sort: true).ifEmpty([])
    } else {
        ch_skani = channel.value([])
    }

    if (params.checkm2_mode.toString() != 'none') {
        QC_CHECKM2_TODO(manifest, candidates, metadata)
        ch_todo = QC_CHECKM2_TODO.out.todo
            .splitText()
            .map { line -> line.trim() }
            .filter { s -> s }
        ch_ck_batches = ch_todo
            .map { s -> tuple(s, true) }
            .join(genomes)
            .map { s, _flag, f -> tuple(s, f) }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .flatMap { lst -> qcBatches(lst.collect { x -> x[1] }, params.qc_batch_size) }
        if (params.checkm2_db) {
            ch_ck_db = channel.value(file(params.checkm2_db, checkIfExists: true))
        } else {
            CHECKM2_DATABASE(ch_todo.first())
            ch_ck_db = CHECKM2_DATABASE.out.db
        }
        CHECKM2_PREDICT(ch_ck_batches, ch_ck_db)
        ch_checkm2 = CHECKM2_PREDICT.out.report.collect(sort: true).ifEmpty([])
    } else {
        ch_checkm2 = channel.value([])
    }

    QC_SUMMARY(
        ch_checkm2,
        SEQKIT_STATS.out.stats.collect(sort: true),
        ch_skani,
        manifest,
        candidates,
        metadata
    )

    emit:
    summary = QC_SUMMARY.out.summary
    pass    = QC_SUMMARY.out.pass
    species = QC_SUMMARY.out.species
    report  = QC_SUMMARY.out.report
}

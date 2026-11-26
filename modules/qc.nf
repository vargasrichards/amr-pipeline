// ---------------------------------------------------------------------------------------------
// Small, species-agnostic QC: CheckM2 completeness/contamination + seqkit assembly stats,
// batched (params.qc_batch_size genomes per job) to avoid thousands of tiny scheduler jobs.
// ---------------------------------------------------------------------------------------------

process CHECKM2_DATABASE {
    tag "CheckM2 DIAMOND db"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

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
    tag "${genomes.size()} genomes"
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
    tag "${genomes.size()} genomes"
    label 'process_low'

    input:
    path genomes, stageAs: 'genomes/*'

    output:
    path 'seqkit_stats.tsv', emit: stats

    script:
    """
    seqkit stats -a -T -j ${task.cpus} genomes/*.fna.gz > seqkit_stats.tsv
    """

    stub:
    """
    printf 'file\\tformat\\ttype\\tnum_seqs\\tsum_len\\tN50\\tGC(%%)\\n' > seqkit_stats.tsv
    for f in genomes/*.fna.gz; do printf '%s\\tFASTA\\tDNA\\t42\\t2100000\\t95000\\t39.7\\n' "\$f"; done >> seqkit_stats.tsv
    """
}

process QC_SUMMARY {
    tag "QC calls"
    label 'process_single'
    cache 'deep'
    publishDir "${params.outdir}/qc", mode: params.publish_mode

    input:
    path reports,  stageAs: 'checkm2/report_*.tsv'
    path stats,    stageAs: 'seqkit/stats_*.tsv'
    path manifest
    path metadata

    output:
    path 'qc_summary.tsv',      emit: summary
    path 'qc_pass.tsv',         emit: pass
    path 'species_summary.tsv', emit: species
    path 'qc_report.txt',       emit: report

    script:
    def meta_arg = metadata ? "--metadata ${metadata}" : ''
    def inc = params.include_species ? "--include-species '${params.include_species}'" : ''
    def exc = params.exclude_species ? "--exclude-species '${params.exclude_species}'" : ''
    """
    qc_summary.py \\
        --checkm2 checkm2/*.tsv --seqkit seqkit/*.tsv --manifest ${manifest} ${meta_arg} \\
        --min-completeness ${params.min_completeness} --max-contamination ${params.max_contamination} \\
        --max-contigs ${params.max_contigs} --min-n50 ${params.min_n50} \\
        --length-tolerance ${params.length_tolerance} --min-species-n ${params.min_species_n_length} \\
        ${params.fail_ani_mismatch ? '--fail-ani-mismatch' : ''} ${inc} ${exc}
    """

    stub:
    def meta_arg = metadata ? "--metadata ${metadata}" : ''
    """
    qc_summary.py --checkm2 checkm2/*.tsv --seqkit seqkit/*.tsv --manifest ${manifest} ${meta_arg} \\
        --min-species-n ${params.min_species_n_length} ${params.fail_ani_mismatch ? '--fail-ani-mismatch' : ''}
    """
}

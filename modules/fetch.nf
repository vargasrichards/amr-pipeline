// ---------------------------------------------------------------------------------------------
// Sequence retrieval with the corrected fetch_genomes.py (paginated NCBI Datasets v2 resolve).
// Downloads go to a PERSISTENT genome store (params.genome_store) that the script resumes natively,
// so genome paths are stable across launches and downstream -resume caching keeps working.
// FETCH_PREPARE / FETCH_DOWNLOAD / FETCH_MERGE are `cache false`: they re-check the store on every
// launch (seconds when complete) and retry only genomes that failed or are missing.
// ---------------------------------------------------------------------------------------------

process FETCH_RESOLVE {
    tag "${accessions.name}"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/fetch", mode: params.publish_mode, saveAs: { fn -> file(fn).name }

    input:
    path accessions

    output:
    path 'res/resolution.tsv', emit: resolution
    path 'res/provenance.json', optional: true, emit: provenance

    script:
    """
    fetch_genomes.py resolve ${accessions} res --replacement ${params.replacement}
    """

    stub:
    """
    mkdir -p res
    printf 'requested\\tstatus\\tresolved\\tresolution\\tnote\\tpaired_accession\\tassembly_name\\torganism\\tassembly_level\\trelease_date\\trevision_identical_flag\\n' > res/resolution.tsv
    grep -v '^#' ${accessions} | awk -F'\\t' 'NF{st=(\$3==""?"ok":\$3); print \$1"\\t"st"\\t"(st=="not_found"?"":\$1)"\\t"(st=="ok"?"exact":"")"\\t\\t\\t\\t"\$2"\\tContig\\t\\t"}' >> res/resolution.tsv
    """
}

process FETCH_PREPARE {
    tag "seed + work list"
    label 'process_single'
    cache false
    publishDir "${params.outdir}/fetch", mode: params.publish_mode, pattern: '{seeded.tsv,prepare_summary.txt}'

    input:
    path resolution
    val store
    val seed_dirs

    output:
    path 'seeded.tsv',          emit: seeded
    path 'prepare_summary.txt', emit: summary

    script:
    """
    seed_genomes.py --resolution ${resolution} --store '${store}' --seed-dirs '${seed_dirs}' --seed-statuses '${params.seed_statuses}'
    """

    stub:
    """
    seed_genomes.py --resolution ${resolution} --store '${store}' --seed-dirs '${seed_dirs}' --seed-statuses '${params.seed_statuses}'
    """
}

process FETCH_DOWNLOAD {
    tag "shard ${shard}/${params.download_shards}"
    label 'internet'
    label 'process_single'
    cache false
    maxForks (params.download_parallel as Integer)

    input:
    tuple path(token), val(shard), val(store)

    output:
    path "download_shard_${shard}.log", emit: log

    script:
    // keep the SUM of all concurrent NCBI clients under the limit (5 req/s, 10 with NCBI_API_KEY)
    def budget = (params.ncbi_rps as Double) - (params.run_metadata ? (params.metadata_rps as Double) : 0d)
    def rps    = Math.max(0.2d, budget / (params.download_parallel as Integer))
    """
    sf="${store}/status/shard_\$(printf '%04d' ${shard}).tsv"
    for attempt in 1 2 3; do
        fetch_genomes.py download '${store}' --shard ${shard} --nshards ${params.download_shards} \\
            --threads ${params.download_threads} --rps ${rps} 2>> download_shard_${shard}.log
        nfail=\$(awk -F'\\t' 'NR>1 && \$3!="ok"' "\$sf" 2>/dev/null | wc -l)
        [ "\$nfail" -eq 0 ] && break
        echo "attempt \$attempt: \$nfail failed - retrying after backoff" >> download_shard_${shard}.log
        sleep \$((attempt * 60))
    done
    """

    stub:
    """
    mkdir -p '${store}/genomes' '${store}/status'
    sf="${store}/status/shard_\$(printf '%04d' ${shard}).tsv"
    printf 'requested\\tresolved\\tdownload\\terror\\tgenome_sha256\\n' > "\$sf"
    awk -F'\\t' 'NR>1 && (\$2=="ok"||\$2=="replaced"){ if ((i++) % ${params.download_shards} == ${shard}) print \$1"\\t"\$3 }' '${store}/resolution.tsv' |
    while IFS=\$'\\t' read -r req res; do
        [ -s "${store}/genomes/\$req.fna.gz" ] || printf '>%s_contig1\\nACGTACGTACGT\\n' "\$req" | gzip -c > "${store}/genomes/\$req.fna.gz"
        printf '%s\\t%s\\tok\\t\\tstub\\n' "\$req" "\$res" >> "\$sf"
    done
    echo stub > download_shard_${shard}.log
    """
}

process FETCH_MERGE {
    tag "manifest"
    label 'process_single'
    cache false
    publishDir "${params.outdir}/fetch", mode: params.publish_mode

    input:
    path resolution
    path seeded
    val store
    path logs

    output:
    path 'genome_manifest.tsv',   emit: manifest
    path 'fetch_summary.txt',     emit: summary
    path 'download_failures.tsv', emit: failures

    script:
    """
    fetch_genomes.py merge '${store}' > store_merge.txt 2>&1 || true   # exits 1 while anything is pending; we report instead
    merge_fetch.py --resolution ${resolution} --seeded ${seeded} --store '${store}' ${params.fail_on_download_error ? '--fail-on-missing' : ''}
    """

    stub:
    """
    merge_fetch.py --resolution ${resolution} --seeded ${seeded} --store '${store}'
    """
}

process FETCH_METADATA {
    tag "NCBI + BV-BRC + BV-BRC AMR"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/metadata", mode: params.publish_mode, saveAs: { fn -> file(fn).name }

    input:
    path resolution, stageAs: 'meta/resolution.tsv'

    output:
    path 'meta/metadata.tsv',               emit: metadata
    path 'meta/bvbrc_amr_phenotypes.tsv',   emit: phenotypes
    path 'meta/phenotypes_collapsed.tsv',   emit: phenotypes_collapsed
    path 'meta/*.{tsv,json,txt}',           emit: all

    script:
    // BV-BRC AMR phenotypes are always requested (phenotypes_collapsed.tsv is part of the contract)
    def src = ((params.metadata_sources ?: 'ncbi,bvbrc').toString().tokenize(',').collect { x -> x.trim() } + ['ncbi', 'bvbrc', 'bvbrc_amr']).unique().join(',')
    """
    fetch_genomes.py metadata meta --sources ${src} --rps ${params.metadata_rps}
    """

    stub:
    """
    printf 'requested\\tspecies\\tncbi_organism\\tncbi_ani_status\\tncbi_ani_best_match_organism\\tncbi_checkm_completeness\\tncbi_checkm_contamination\\n' > meta/metadata.tsv
    awk -F'\\t' 'NR>1{print \$1"\\t"\$8"\\t"\$8"\\tOK\\t"\$8"\\t99.1\\t0.4"}' meta/resolution.tsv >> meta/metadata.tsv
    printf 'requested\\tgenome_id\\tantibiotic\\tresistant_phenotype\\tevidence\\n' > meta/bvbrc_amr_phenotypes.tsv
    printf 'sample\\tantibiotic\\tphenotype\\tn_records\\n' > meta/phenotypes_collapsed.tsv
    awk -F'\\t' 'NR>1{print \$1"\\tpenicillin\\tSusceptible\\t1"}' meta/resolution.tsv >> meta/phenotypes_collapsed.tsv
    """
}

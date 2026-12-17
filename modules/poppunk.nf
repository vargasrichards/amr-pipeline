// ---------------------------------------------------------------------------------------------
// PopPUNK lineage assignment, PER SPECIES.
//  * species listed in params.poppunk_db_sheet (species,db,external_clusters) -> poppunk_assign against that DB
//  * otherwise, with params.poppunk_auto_db, the published database for the species (POPPUNK_DB below; e.g. GPS
//    for S. pneumoniae -> GPSCs) is downloaded once and reused
//  * other species with >= params.poppunk_denovo_min genomes and params.poppunk_denovo = true
//    -> de novo: --create-db, --fit-model dbscan, then refine (falls back to the dbscan fit)
// ---------------------------------------------------------------------------------------------

// Published reference database for one species (catalogue: assets/poppunk_db_catalogue.tsv, from
// https://www.bacpop.org/poppunk-databases/).  storeDir: downloaded once into params.poppunk_db_store/<species_key>/
// and reused by every later run (the task is skipped when the folder is complete).  Runs where the internet is.
include { storeRetryGuard } from './store'

process POPPUNK_DB {
    tag "${meta.species}"
    label 'internet'
    cpus 4
    memory 4.GB
    time { 6.h * task.attempt }
    // -stub runs (e.g. env pre-builds) store under stub/ so placeholders never reach a real run
    storeDir { "${params.poppunk_db_store}/${workflow.stubRun ? 'stub/' : ''}${meta.skey}" }

    input:
    tuple val(meta), path(catalogue)

    output:
    tuple val(meta), path('poppunk_db/*', type: 'dir'), path('poppunk_db/external_clusters.csv'), emit: db
    path 'poppunk_db/poppunk_db.json', emit: info

    script:
    def ver = params.poppunk_db_version ? "--version ${params.poppunk_db_version}" : ''
    """
    ${storeRetryGuard(task, 'poppunk_db')}
    python3 "${projectDir}/bin/provision_poppunk_db.py" --species "${meta.species}" --dest poppunk_db --catalogue ${catalogue} \\
        --flavour ${params.poppunk_db_flavour} ${ver} --protocol ${params.poppunk_db_protocol} --threads ${task.cpus}
    rm -f poppunk_db/*.tar.gz poppunk_db/*.tar.bz2
    """

    stub:
    """
    ${storeRetryGuard(task, 'poppunk_db')}
    mkdir -p poppunk_db/${meta.skey}_stub_refs
    touch poppunk_db/${meta.skey}_stub_refs/${meta.skey}_stub_refs.h5 poppunk_db/external_clusters.csv
    echo '{"species": "${meta.species}", "version": "stub", "db_dir": "${meta.skey}_stub_refs"}' > poppunk_db/poppunk_db.json
    """
}

process POPPUNK_ASSIGN {
    tag "${meta.species} (${meta.n})"
    label 'process_high'
    memory { task.attempt * 1.GB * (16 + meta.n.intdiv(200)) }
    time   { task.attempt * 1.h * (meta.n < 2000 ? 8 : 24) }
    publishDir path: { "${params.outdir}/poppunk/${meta.skey}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*'), path(db), path(external)

    output:
    tuple val(meta), path('lineages.csv'), emit: lineages
    path 'poppunk_assign/*_clusters.csv',  emit: raw

    script:
    def ext_arg = external ? "--external-clustering ${external}" : ''
    """
    for f in genomes/*.fna.gz; do printf '%s\\t%s\\n' "\$(basename "\$f" .fna.gz)" "\$f"; done > qfile.txt
    poppunk_assign --db ${db} --query qfile.txt --output poppunk_assign --threads ${task.cpus} ${ext_arg} ${params.poppunk_assign_args}
    CL=\$(ls poppunk_assign/*_clusters.csv | grep -v '_external_clusters.csv' | head -1)
    EXT=\$(ls poppunk_assign/*_external_clusters.csv 2>/dev/null | head -1 || true)
    poppunk_lineages.py --clusters "\$CL" --external "\${EXT}" --species "${meta.species}" --species-key ${meta.skey} --mode assign --samples qfile.txt
    """

    stub:
    """
    mkdir -p poppunk_assign
    for f in genomes/*.fna.gz; do printf '%s\\t%s\\n' "\$(basename "\$f" .fna.gz)" "\$f"; done > qfile.txt
    { echo Taxon,Cluster; i=0; cut -f1 qfile.txt | while read s; do echo "\$s,\$(( (i++ % 2) + 1 ))"; done; } > poppunk_assign/poppunk_assign_clusters.csv
    { echo sample,GPSC; i=0; cut -f1 qfile.txt | while read s; do echo "\$s,\$(( (i++ % 2) + 1 ))"; done; } > poppunk_assign/poppunk_assign_external_clusters.csv
    poppunk_lineages.py --clusters poppunk_assign/poppunk_assign_clusters.csv --external poppunk_assign/poppunk_assign_external_clusters.csv \\
        --species "${meta.species}" --species-key ${meta.skey} --mode assign --samples qfile.txt
    """
}

process POPPUNK_DENOVO {
    tag "${meta.species} (${meta.n})"
    label 'process_high'
    memory { task.attempt * 1.GB * (16 + meta.n.intdiv(150)) }
    time   { task.attempt * 1.h * (meta.n < 2000 ? 12 : 48) }
    publishDir path: { "${params.outdir}/poppunk/${meta.skey}" }, mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.h5') || fn.endsWith('.npy') ? null : fn }   // don't copy large sketches/distances

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')

    output:
    tuple val(meta), path('lineages.csv'), emit: lineages
    path 'pp_db',                          emit: db
    path 'pp_refine', optional: true,      emit: refine

    script:
    """
    for f in genomes/*.fna.gz; do printf '%s\\t%s\\n' "\$(basename "\$f" .fna.gz)" "\$f"; done > rfile.txt
    poppunk --create-db --r-files rfile.txt --output pp_db --threads ${task.cpus} ${params.poppunk_denovo_args}
    poppunk --fit-model ${params.poppunk_denovo_model} --ref-db pp_db --output pp_db --threads ${task.cpus}
    CL=pp_db/pp_db_clusters.csv
    if poppunk --fit-model refine --ref-db pp_db --model-dir pp_db --output pp_refine --threads ${task.cpus}; then
        CL=pp_refine/pp_refine_clusters.csv
    else
        echo "WARNING: refine failed for ${meta.species}; using the ${params.poppunk_denovo_model} fit" >&2
    fi
    poppunk_lineages.py --clusters "\$CL" --species "${meta.species}" --species-key ${meta.skey} --mode denovo_${params.poppunk_denovo_model} --samples rfile.txt
    """

    stub:
    """
    mkdir -p pp_db
    for f in genomes/*.fna.gz; do printf '%s\\t%s\\n' "\$(basename "\$f" .fna.gz)" "\$f"; done > rfile.txt
    { echo Taxon,Cluster; cut -f1 rfile.txt | while read s; do echo "\$s,1"; done; } > pp_db/pp_db_clusters.csv
    poppunk_lineages.py --clusters pp_db/pp_db_clusters.csv --species "${meta.species}" --species-key ${meta.skey} --mode denovo_stub --samples rfile.txt
    """
}

process MAKE_CLUSTERS {
    tag "lineage clusters"
    label 'process_single'
    cache 'deep'
    publishDir "${params.outdir}/lineages", mode: params.publish_mode

    input:
    path lineages, stageAs: 'lineages/lin_*.csv'
    path qc_summary

    output:
    path 'membership.csv',      emit: membership
    path 'cluster_summary.tsv', emit: summary
    path 'sample_lineages.tsv', emit: samples

    script:
    """
    make_clusters.py --lineages lineages/*.csv --qc ${qc_summary} \\
        --min-size ${params.gubbins_min_size} --max-size ${params.gubbins_max_size} --seed ${params.gubbins_seed}
    """

    stub:
    """
    make_clusters.py --lineages lineages/*.csv --qc ${qc_summary} \\
        --min-size ${params.gubbins_min_size} --max-size ${params.gubbins_max_size} --seed ${params.gubbins_seed}
    """
}

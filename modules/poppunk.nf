// ---------------------------------------------------------------------------------------------
// PopPUNK lineage assignment, PER SPECIES.
//  * species listed in params.poppunk_db_sheet (species,db,external_clusters) -> poppunk_assign
//    against the published reference database (e.g. GPS for S. pneumoniae -> GPSCs)
//  * other species with >= params.poppunk_denovo_min genomes and params.poppunk_denovo = true
//    -> de novo: --create-db, --fit-model dbscan, then refine (falls back to the dbscan fit)
// ---------------------------------------------------------------------------------------------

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

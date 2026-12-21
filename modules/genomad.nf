// ---------------------------------------------------------------------------------------------
// geNomad (plasmids, viruses, proviruses), docs/CONTRACT.md genomad/.
//   GENOMAD_DB  `genomad download-database` (only when params.genomad_db is null; ~1.4 GB)
//   GENOMAD     batched (params.annot_batch_size genomes/task):
//               `genomad end-to-end --cleanup --splits ${params.genomad_splits} ${params.genomad_mode}`.
//               Keeps only <sample>/<sample>_summary/ (.fna/.faa gzipped) plus <sample>_contigs.tsv (contig,
//               length, description: FASTA headers for replicon labels and contig lengths), packed into ONE
//               batch archive genomad_<species_key>_b<NNNNN>.tar (published in raw/ with params.publish_raw;
//               read in place by the collation scripts, bin/amrlib.py). A failing genome is written to
//               genomad_status.tsv (ok | failed) and never fails the batch.
// Per-genome element tables are built by bin/collate_genomad.py (modules/collate.nf).
// ---------------------------------------------------------------------------------------------

process GENOMAD_DB {
    tag "geNomad db"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

    output:
    path 'genomad_db', emit: db

    script:
    """
    genomad download-database .
    test -s genomad_db/version.txt
    """

    stub:
    """
    mkdir -p genomad_db && echo stub > genomad_db/version.txt
    """
}

process GENOMAD {
    tag "${meta.species ?: 'all'} batch ${meta.batch}"
    label 'process_medium'
    publishDir "${params.outdir}/genomad", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.tar') && params.publish_raw ? "raw/${fn}" : null }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')
    path db

    output:
    path 'genomad_*.tar',       emit: results
    path 'genomad_status.tsv',  emit: status
    path 'genomad_version.txt', emit: version

    script:
    def arc = "genomad_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    { echo "genomad \$(genomad --version 2>/dev/null | tail -1)"; echo "database \$(cat ${db}/version.txt 2>/dev/null)"; echo "options end-to-end --cleanup --splits ${params.genomad_splits} ${params.genomad_mode}"; } > genomad_version.txt
    printf 'sample\\tstatus\\tmessage\\n' > genomad_status.tsv
    mkdir -p per_genome
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        case "\$f" in *.gz) gzip -cd "\$f" > "\$s.fna" ;; *) cp -L "\$f" "\$s.fna" ;; esac   # file name = output prefix
        if genomad end-to-end ${params.genomad_mode} --cleanup --splits ${params.genomad_splits} --threads ${task.cpus} \\
               "\$s.fna" "out_\$s" ${db} > "\$s.log" 2>&1 \\
           && [ -s "out_\$s/\${s}_summary/\${s}_virus_summary.tsv" ]; then
            sd="out_\$s/\${s}_summary"
            gzip -f "\$sd"/*.fna "\$sd"/*.faa 2>/dev/null || true
            awk 'BEGIN{OFS="\\t"; print "contig","length","description"}
                 /^>/ { if (id != "") print id, n, d; h=substr(\$0,2); id=h; sub(/[ \\t].*/,"",id);
                        d=h; if (d==id) d=""; else sub(/^[^ \\t]+[ \\t]+/,"",d); gsub(/\\t/," ",d); n=0; next }
                 { n += length(\$0) }
                 END { if (id != "") print id, n, d }' "\$s.fna" > "\$sd/\${s}_contigs.tsv"
            mkdir -p "per_genome/\$s" && mv "\$sd" "per_genome/\$s/"
            printf '%s\\tok\\t\\n' "\$s" >> genomad_status.tsv
        else
            msg=\$(grep -iE 'error|killed|memory|space' "\$s.log" | grep -v '^ *File' | tail -1 | tr -d '\\033' | sed 's/\\[[0-9;]*m//g' | tr '\\t' ' ' | cut -c1-200)
            printf '%s\\tfailed\\t%s\\n' "\$s" "\$msg" >> genomad_status.tsv
            echo "[geNomad] \$s failed: \$msg" >&2
        fi
        rm -rf "\$s.fna" "out_\$s" "\$s.log"
    done
    # one archive per batch instead of one folder of files per genome (members <sample>/<sample>_summary/...)
    shopt -s nullglob; set -- per_genome/*; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} -C per_genome "\${@#per_genome/}" && rm -rf per_genome; else head -c 10240 /dev/zero > ${arc}; fi
    """

    stub:
    def arc = "genomad_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    printf 'genomad stub\\n' > genomad_version.txt
    printf 'sample\\tstatus\\tmessage\\n' > genomad_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        sd="per_genome/\$s/\${s}_summary"; mkdir -p "\$sd"
        printf 'seq_name\\tlength\\ttopology\\tn_genes\\tgenetic_code\\tplasmid_score\\tfdr\\tn_hallmarks\\tmarker_enrichment\\tconjugation_genes\\tamr_genes\\n' > "\$sd/\${s}_plasmid_summary.tsv"
        printf 'seq_name\\tlength\\ttopology\\tcoordinates\\tn_genes\\tgenetic_code\\tvirus_score\\tfdr\\tn_hallmarks\\tmarker_enrichment\\ttaxonomy\\n' > "\$sd/\${s}_virus_summary.tsv"
        printf 'contig\\tlength\\tdescription\\n' > "\$sd/\${s}_contigs.tsv"
        printf '%s\\tok\\t\\n' "\$s" >> genomad_status.tsv
    done
    # one archive per batch instead of one folder of files per genome (members <sample>/<sample>_summary/...)
    shopt -s nullglob; set -- per_genome/*; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} -C per_genome "\${@#per_genome/}" && rm -rf per_genome; else head -c 10240 /dev/zero > ${arc}; fi
    """
}

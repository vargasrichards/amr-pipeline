// ---------------------------------------------------------------------------------------------
// AMRFinderPlus with --organism (point mutations + species-specific filtering).
// nf-core/funcscan runs AMRFinderPlus WITHOUT --organism (acquired genes only), so this step adds the
// curated mutation catalogue for species that have one. The organism is mapped per species from
// `amrfinder -l` (exact Genus_species, else genus, Shigella -> Escherichia); species without a
// catalogue run without --organism. Batched per species (params.amrfinder_batch_size genomes/job).
// ---------------------------------------------------------------------------------------------

process AMRFINDER_UPDATE {
    tag "AMRFinderPlus db"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

    output:
    path 'amrfinder_db', emit: db

    script:
    """
    amrfinder_update -d amrfinder_db
    """

    stub:
    """
    mkdir -p amrfinder_db/latest
    """
}

process AMRFINDER_ORGANISM {
    tag "${meta.species} (${genomes.size()})"
    label 'process_low'
    publishDir "${params.outdir}/amrfinderplus_organism", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.amrfinder.tsv') ? "per_genome/${fn}" : null }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')
    path db

    output:
    path '*.amrfinder.tsv',  emit: tsv
    path 'organism_used.tsv', emit: organism

    script:
    """
    D=${db}; [ -d "\$D/latest" ] && D="\$D/latest"
    amrfinder -l -d "\$D" 2>&1 | grep -oE '[A-Z][a-z]+(_[a-z]+)*' | sort -u > orgs.txt
    sp=\$(echo "${meta.species}" | tr ' ' '_'); genus=\${sp%%_*}
    [ "\$genus" = "Shigella" ] && genus=Escherichia
    if grep -qx "\$sp" orgs.txt; then ORG="\$sp"; elif grep -qx "\$genus" orgs.txt; then ORG="\$genus"; else ORG=""; fi
    ORGARG=""; [ -n "\$ORG" ] && ORGARG="--organism \$ORG"

    : > organism_used.tsv
    for f in genomes/*.fna.gz; do
        s=\$(basename "\$f" .fna.gz)
        gzip -cd "\$f" > "\$s.fna"
        amrfinder --nucleotide "\$s.fna" \$ORGARG ${params.amrfinder_plus ? '--plus' : ''} --name "\$s" \\
            --threads ${task.cpus} -d "\$D" --output "\$s.amrfinder.tsv.tmp" --quiet \\
            && mv "\$s.amrfinder.tsv.tmp" "\$s.amrfinder.tsv"
        rm -f "\$s.fna"
        printf '%s\\t%s\\t%s\\n' "\$s" "${meta.species}" "\${ORG:-none}" >> organism_used.tsv
    done
    """

    stub:
    """
    : > organism_used.tsv
    for f in genomes/*.fna.gz; do s=\$(basename "\$f" .fna.gz)
        printf 'Name\\tElement symbol\\tType\\n%s\\tstub\\tAMR\\n' "\$s" > "\$s.amrfinder.tsv"
        printf '%s\\t%s\\tstub\\n' "\$s" "${meta.species}" >> organism_used.tsv; done
    """
}

// ---------------------------------------------------------------------------------------------
// AMRFinderPlus with --organism (point mutations + species-specific filtering), docs/CONTRACT.md amrfinder/.
//   AMRFINDER_UPDATE    download the database once (only when params.amrfinder_db is null)
//   AMRFINDER_ORGANISM  batched per species (params.annot_batch_size genomes/task). The organism is mapped per
//                       species from `amrfinder -l` (exact Genus_species, else genus, Shigella -> Escherichia);
//                       species without a catalogue run without --organism. --plus when params.amrfinder_plus.
//                       Always --print_node (adds 'Hierarchy node', required by AMRrules; modules/amrrules.nf).
//                       Emits ONE batch archive amrfinder_<species_key>_b<NNNNN>.tar holding a <sample>.amrfinder.tsv
//                       per genome (header-only = no hits), organism_used.tsv (sample, species, organism; organism
//                       empty = none), amrfinder_status.tsv and amrfinder_version.txt. The archive (not one file
//                       per genome) is what is kept and published (raw/, params.publish_raw); the collation
//                       scripts read its members in place (bin/amrlib.py). A failing genome is recorded in the
//                       status file and never fails the batch.
// Standardisation/filtering into amrfinder_hits.tsv etc. happens in bin/collate_amrfinder.py (modules/collate.nf).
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
    test -d amrfinder_db/latest
    """

    stub:
    """
    mkdir -p amrfinder_db/latest
    """
}

process AMRFINDER_ORGANISM {
    tag "${meta.species} batch ${meta.batch} (${[genomes].flatten().size()})"
    label 'process_low'
    publishDir "${params.outdir}/amrfinder", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.tar') && params.publish_raw ? "raw/${fn}" : null }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')
    path db

    output:
    path 'amrfinder_*.tar',       emit: tsv
    path 'organism_used.tsv',     emit: organism
    path 'amrfinder_status.tsv',  emit: status
    path 'amrfinder_version.txt', emit: version

    script:
    def plus = params.amrfinder_plus ? '--plus' : ''
    def arc = "amrfinder_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    D=${db}; [ -d "\$D/latest" ] && D="\$D/latest"
    { echo "amrfinder \$(amrfinder --version 2>/dev/null)"; echo "database \$(cat "\$D/version.txt" 2>/dev/null)"; echo "options ${plus} --print_node"; } > amrfinder_version.txt
    amrfinder -l -d "\$D" 2>&1 | grep -oE '[A-Z][a-z]+(_[a-z]+)*' | sort -u > orgs.txt
    sp=\$(echo "${meta.species}" | tr ' ' '_'); genus=\${sp%%_*}
    [ "\$genus" = "Shigella" ] && genus=Escherichia
    ORG="${params.amrfinder_organism ?: ''}"   # override (e.g. Enterobacter_cloacae for E. hormaechei); else species, genus
    if [ -n "\$ORG" ]; then grep -qx "\$ORG" orgs.txt || { echo "amrfinder_organism \$ORG is not an AMRFinderPlus organism (amrfinder -l)" >&2; exit 1; }
    elif grep -qx "\$sp" orgs.txt; then ORG="\$sp"; elif grep -qx "\$genus" orgs.txt; then ORG="\$genus"; else ORG=""; fi
    ORGARG=""; [ -n "\$ORG" ] && ORGARG="--organism \$ORG"

    printf 'sample\\tspecies\\torganism\\n' > organism_used.tsv
    printf 'sample\\tstatus\\tmessage\\n' > amrfinder_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        case "\$f" in *.gz) gzip -cd "\$f" > "\$s.fna" ;; *) cp -L "\$f" "\$s.fna" ;; esac
        if amrfinder --nucleotide "\$s.fna" \$ORGARG ${plus} --print_node --name "\$s" \\
            --threads ${task.cpus} -d "\$D" --output "\$s.amrfinder.tsv.tmp" --quiet 2> "\$s.log"; then
            mv "\$s.amrfinder.tsv.tmp" "\$s.amrfinder.tsv"
            printf '%s\\tok\\t\\n' "\$s" >> amrfinder_status.tsv
        else
            msg=\$(grep -iE 'error|killed|memory' "\$s.log" | tail -1 | tr -d '\\033' | sed 's/\\[[0-9;]*m//g' | tr '\\t' ' ' | cut -c1-200)
            printf '%s\\tfailed\\t%s\\n' "\$s" "\$msg" >> amrfinder_status.tsv
            echo "[AMRFinderPlus] \$s failed: \$msg" >&2
            rm -f "\$s.amrfinder.tsv.tmp"
        fi
        rm -f "\$s.fna" "\$s.log"
        printf '%s\\t%s\\t%s\\n' "\$s" "${meta.species}" "\$ORG" >> organism_used.tsv
    done
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.amrfinder.tsv; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """

    stub:
    def arc = "amrfinder_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    printf 'amrfinder stub\\n' > amrfinder_version.txt
    printf 'sample\\tspecies\\torganism\\n' > organism_used.tsv
    printf 'sample\\tstatus\\tmessage\\n' > amrfinder_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        printf 'Name\\tProtein id\\tContig id\\tStart\\tStop\\tStrand\\tElement symbol\\tElement name\\tScope\\tType\\tSubtype\\tClass\\tSubclass\\tMethod\\tTarget length\\tReference sequence length\\t%% Coverage of reference\\t%% Identity to reference\\tAlignment length\\tClosest reference accession\\tClosest reference name\\tHMM accession\\tHMM description\\tHierarchy node\\n' > "\$s.amrfinder.tsv"
        printf '%s\\tok\\t\\n' "\$s" >> amrfinder_status.tsv
        printf '%s\\t%s\\t\\n' "\$s" "${meta.species}" >> organism_used.tsv
    done
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.amrfinder.tsv; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """
}

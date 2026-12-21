// ---------------------------------------------------------------------------------------------
// RGI (CARD Resistance Gene Identifier), docs/CONTRACT.md rgi/.
//   CARD_DOWNLOAD  fetch the CARD data tarball for params.card_version (only when params.card_db is null)
//   RGI_DB         load CARD once: `rgi load --card_json card.json --local` and pre-build the DIAMOND/BLAST
//                  databases (first `rgi main` would otherwise write them into localDB from every task);
//                  emits card_db/ = {localDB/, card.json, card_version.txt}, staged read-only into RGI_MAIN
//   RGI_MAIN       batched (params.annot_batch_size genomes/task): `rgi main -t contig -a DIAMOND --local --clean`
//                  [+ --low_quality, --include_loose, --include_nudge from params]; one batch archive
//                  rgi_<species_key>_b<NNNNN>.tar holding a gzipped <sample>.rgi.txt.gz per genome (published in
//                  raw/ with params.publish_raw); a failing genome is recorded in rgi_status.tsv and never
//                  fails the batch.
// Filtering (Loose, identity/coverage, variant-model genus, intrinsic genes) happens in bin/collate_rgi.py.
// ---------------------------------------------------------------------------------------------

process CARD_DOWNLOAD {
    tag "CARD ${params.card_version}"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

    output:
    path "card-data-${params.card_version}.tar.bz2", emit: card

    script:
    """
    curl -fsSL --retry 3 -o card-data-${params.card_version}.tar.bz2 \\
        https://card.mcmaster.ca/download/0/broadstreet-v${params.card_version}.tar.bz2
    """

    stub:
    """
    mkdir -p stubcard && printf '{"_version": "${params.card_version}"}\\n' > stubcard/card.json
    tar -cjf card-data-${params.card_version}.tar.bz2 -C stubcard card.json
    """
}

process RGI_DB {
    tag "CARD localDB"
    label 'process_low'
    publishDir "${params.outdir}/databases", mode: params.publish_mode

    input:
    path card, stageAs: 'card_input/*'      // card.json or a CARD data tarball (*.tar.bz2 / *.tar.gz)

    output:
    path 'card_db',                       emit: db
    path 'card_db/card_version.txt',      emit: version

    script:
    """
    mkdir -p card_db && cd card_db
    case "${card}" in
        *.json)            cp -L "../${card}" card.json ;;
        *.tar.bz2|*.tar.gz|*.tgz|*.tar)
                           mkdir -p x && tar -xf "../${card}" -C x && mv "\$(find x -name card.json | head -1)" card.json && rm -rf x ;;
        *) echo "card_db must be card.json or a CARD data tarball: ${card}" >&2; exit 1 ;;
    esac
    rgi load --card_json card.json --local
    # pre-build the DIAMOND/BLAST databases with a throw-away run (rgi main writes them on first use)
    python3 -c "import random; random.seed(1); print('>dummy'); print(''.join(random.choice('ACGT') for _ in range(3000)))" > dummy.fna
    rgi main -i dummy.fna -o dummy -t contig -a DIAMOND --local --clean -n ${task.cpus} > /dev/null 2>&1 || true
    rm -f dummy.fna dummy.txt dummy.json
    test -s localDB/protein.db.dmnd
    python3 -c "import json; print(json.load(open('card.json')).get('_version', ''))" > card_version.txt
    echo "card_version \$(cat card_version.txt); expected params.card_version=${params.card_version}" >&2
    """

    stub:
    """
    mkdir -p card_db/localDB && touch card_db/localDB/protein.db.dmnd
    printf '{"_version": "${params.card_version}"}\\n' > card_db/card.json
    echo "${params.card_version}" > card_db/card_version.txt
    """
}

process RGI_MAIN {
    tag "${meta.species ?: 'all'} batch ${meta.batch}"
    label 'process_low'
    publishDir "${params.outdir}/rgi", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.tar') && params.publish_raw ? "raw/${fn}" : null }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')
    path db

    output:
    path 'rgi_*.tar',        emit: txt
    path 'rgi_status.tsv',   emit: status
    path 'rgi_version.txt',  emit: version

    script:
    def opts = [params.rgi_low_quality ? '--low_quality' : '',
                params.rgi_include_loose ? '--include_loose' : '',
                params.rgi_include_nudge ? '--include_nudge' : ''].findAll { o -> o }.join(' ')
    def arc = "rgi_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    ln -s ${db}/localDB localDB
    { echo "rgi \$(rgi main --version 2>/dev/null | tail -1)"; echo "card \$(cat ${db}/card_version.txt)"; echo "options -t contig -a DIAMOND --local --clean ${opts}"; } > rgi_version.txt
    printf 'sample\\tstatus\\tmessage\\n' > rgi_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        case "\$f" in *.gz) gzip -cd "\$f" > "\$s.fna" ;; *) cp -L "\$f" "\$s.fna" ;; esac
        if rgi main -i "\$s.fna" -o "\$s" -t contig -a DIAMOND --local --clean ${opts} -n ${task.cpus} > "\$s.log" 2>&1 \\
           && [ -f "\$s.txt" ]; then
            gzip -c "\$s.txt" > "\$s.rgi.txt.gz"
            printf '%s\\tok\\t\\n' "\$s" >> rgi_status.tsv
        else
            msg=\$(grep -iE 'error|killed|memory' "\$s.log" | tail -1 | tr -d '\\033' | sed 's/\\[[0-9;]*m//g' | tr '\\t' ' ' | cut -c1-200)
            printf '%s\\tfailed\\t%s\\n' "\$s" "\$msg" >> rgi_status.tsv
            echo "[RGI] \$s failed: \$msg" >&2
        fi
        rm -f "\$s.fna" "\$s.txt" "\$s.json" "\$s.log"
    done
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.rgi.txt.gz; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """

    stub:
    def arc = "rgi_${meta.skey ?: 'all'}_b${String.format('%05d', meta.batch as Integer)}.tar"
    """
    printf 'rgi stub\\ncard stub\\n' > rgi_version.txt
    printf 'sample\\tstatus\\tmessage\\n' > rgi_status.tsv
    for f in genomes/*; do
        s=\$(basename "\$f"); s=\${s%.gz}; s=\${s%.fna}; s=\${s%.fasta}; s=\${s%.fa}
        printf 'ORF_ID\\tContig\\tStart\\tStop\\tOrientation\\tCut_Off\\tPass_Bitscore\\tBest_Hit_Bitscore\\tBest_Hit_ARO\\tBest_Identities\\tARO\\tModel_type\\tSNPs_in_Best_Hit_ARO\\tOther_SNPs\\tDrug Class\\tResistance Mechanism\\tAMR Gene Family\\tPredicted_DNA\\tPredicted_Protein\\tCARD_Protein_Sequence\\tPercentage Length of Reference Sequence\\tID\\tModel_ID\\tNudged\\tNote\\tHit_Start\\tHit_End\\tAntibiotic\\tAST_Source\\n' | gzip -c > "\$s.rgi.txt.gz"
        printf '%s\\tok\\t\\n' "\$s" >> rgi_status.tsv
    done
    # one archive per batch instead of one file per genome (empty batch: a valid empty tar; busybox-safe)
    shopt -s nullglob; set -- *.rgi.txt.gz; shopt -u nullglob
    if [ \$# -gt 0 ]; then tar -cf ${arc} "\$@" && rm -f "\$@"; else head -c 10240 /dev/zero > ${arc}; fi
    """
}

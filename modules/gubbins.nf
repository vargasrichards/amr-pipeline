// ---------------------------------------------------------------------------------------------
// Recombination-aware phylogeny per lineage cluster: SKA2 reference-mapped whole-genome alignment
// (reference = best assembly in the cluster) -> Gubbins -> recombination-masked alignment.
// Gubbins is only meaningful WITHIN a lineage, hence per species x PopPUNK cluster.
// ---------------------------------------------------------------------------------------------

process SKA_ALIGN {
    tag "${meta.id} (${meta.n})"
    label 'process_medium'
    memory { task.attempt * 1.GB * (4 + meta.n.intdiv(50)) }

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')

    output:
    tuple val(meta), path("${meta.id}.aln.fa"), emit: aln

    script:
    """
    gzip -cd genomes/${meta.ref}.fna.gz > ref.fa
    for f in genomes/*.fna.gz; do printf '%s\\t%s\\n' "\$(basename "\$f" .fna.gz)" "\$f"; done > input.tsv
    ska build -o cluster -k ${params.ska_k} --threads ${task.cpus} -f input.tsv
    ska map ref.fa cluster.skf -o raw.aln --threads ${task.cpus}
    # one record per sample (concatenates per-contig records if the reference is multi-contig)
    awk '/^>/{n=substr(\$1,2); if(!(n in s)){s[n]=1; o[++k]=n}; next} {q[n]=q[n] \$0}
         END{for(i=1;i<=k;i++){print ">"o[i]; print q[o[i]]}}' raw.aln > ${meta.id}.aln.fa
    nseq=\$(grep -c '^>' ${meta.id}.aln.fa); nin=\$(wc -l < input.tsv)
    nlen=\$(awk '!/^>/{print length(\$0)}' ${meta.id}.aln.fa | sort -u | wc -l)
    if [ "\$nseq" -ne "\$nin" ] || [ "\$nlen" -ne 1 ]; then
        echo "alignment check failed: \$nseq sequences for \$nin genomes, \$nlen distinct lengths" >&2; exit 1
    fi
    """

    stub:
    """
    for f in genomes/*.fna.gz; do printf '>%s\\nACGTACGTAC\\n' "\$(basename "\$f" .fna.gz)"; done > ${meta.id}.aln.fa
    """
}

process GUBBINS {
    tag "${meta.id} (${meta.n})"
    label 'process_medium'
    memory { task.attempt * 1.GB * (4 + meta.n.intdiv(25)) }
    time   { task.attempt * 1.h * (meta.n <= 100 ? 12 : (meta.n <= 300 ? 48 : 96)) }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }   // one failing cluster must not stop the run
    maxRetries 2
    publishDir path: { "${params.outdir}/gubbins/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(aln)

    output:
    tuple val(meta), path("${meta.id}.final_tree.tre"),               emit: tree
    tuple val(meta), path("${meta.id}.recombination_predictions.gff"), emit: gff
    tuple val(meta), path("${meta.id}.per_branch_statistics.csv"),    emit: stats
    path "${meta.id}.*",                                              emit: all

    script:
    """
    run_gubbins.py --prefix ${meta.id} --threads ${task.cpus} ${params.gubbins_args} ${aln}
    mask_gubbins_aln.py --aln ${aln} --gff ${meta.id}.recombination_predictions.gff --out ${meta.id}.masked.aln.fa
    """

    stub:
    """
    echo '(a,b);' > ${meta.id}.final_tree.tre
    echo '##gff-version 3' > ${meta.id}.recombination_predictions.gff
    printf 'Node\\tTotal SNPs\\tNumber of SNPs Inside Recombinations\\tNumber of SNPs Outside Recombinations\\tNumber of Recombination Blocks\\tr/m\\n' > ${meta.id}.per_branch_statistics.csv
    """
}

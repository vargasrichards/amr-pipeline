// ---------------------------------------------------------------------------------------------
// MGE clustering and length-bin analysis of geNomad elements (docs/CONTRACT.md mge_clusters/).
//   MGE_SEQUENCES        bin/mge_sequences.py: element sequences of every genome -> plasmid.fna, virus.fna (+ ids)
//   VCLUST               vclust deduplicate -> prefilter -> align -> cluster, once per group (identical copies
//                        clustered once; --max-seqs / --kmers-fraction bound the prefilter on large redundant sets;
//                        mge_cluster_mode 'kmer' skips the alignment and clusters on Kmer-db identities):
//                          plasmid  plasmid taxonomic units (PTUs), IMG/PR settings (vclust wiki 6.8):
//                                   prefilter --min-kmers 20 --min-ident 0.5; align --out-ani 0.70 --out-qcov 0.50;
//                                   Leiden on gANI >= 0.35, resolution 0.9
//                          virus    viruses + proviruses -> vOTUs, MIUViG (vclust wiki 6.2):
//                                   prefilter --min-ident 0.95; Leiden on ANI >= 0.95 with query coverage >= 0.85
//                        every threshold is a parameter (mge_plasmid_*, mge_virus_*)
//   MGE_CLUSTER_SUMMARY  bin/mge_clusters.py: per-element clusters, per-cluster summary, length bins (mge_length_bins)
// A failing VCLUST group does not stop the run: its elements are reported unclustered, length bins still written.
// ---------------------------------------------------------------------------------------------

process MGE_SEQUENCES {
    tag "geNomad elements"
    label 'process_single'
    memory { 4.GB * task.attempt }

    input:
    path results, stageAs: 'per_genome/*'
    path elements

    output:
    tuple val('plasmid'), path('plasmid.fna'), emit: plasmid
    tuple val('virus'),   path('virus.fna'),   emit: virus
    path 'mge_ids.tsv',                        emit: ids

    script:
    """
    mkdir -p per_genome
    mge_sequences.py --per-genome per_genome --elements ${elements} --min-length ${params.mge_cluster_min_length} --outdir .
    """

    stub:
    """
    mkdir -p per_genome
    mge_sequences.py --per-genome per_genome --elements ${elements} --min-length ${params.mge_cluster_min_length} --outdir .
    """
}

process VCLUST {
    tag "${group}"
    label 'process_high'
    memory { 32.GB * task.attempt }
    time   { 24.h * task.attempt }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir "${params.outdir}/mge_clusters/vclust", mode: params.publish_mode, pattern: '*.{tsv,txt}'

    input:
    tuple val(group), path(fasta)

    output:
    tuple val(group), path("${group}_clusters.tsv"), emit: clusters
    path "${group}_vclust_version.txt",              emit: version

    script:
    def plasmid = group == 'plasmid'
    def kmer    = params.mge_cluster_mode == 'kmer'
    def batch   = (params.mge_vclust_batch_size as Integer) > 0 ? "--batch-size ${params.mge_vclust_batch_size}" : ''
    def pre = (plasmid ? "--min-kmers ${params.mge_plasmid_min_kmers} --min-ident ${params.mge_plasmid_min_ident}"
                       : "--min-ident ${params.mge_virus_ani}") +
              " --max-seqs ${params.mge_vclust_max_seqs} --kmers-fraction ${params.mge_vclust_kmers_fraction} ${batch}"
    def aln = plasmid ? "--out-ani ${params.mge_plasmid_ani} --out-qcov ${params.mge_plasmid_qcov}" : ''
    def clu = plasmid ? "--algorithm leiden --metric gani --gani ${params.mge_plasmid_gani} --leiden-resolution ${params.mge_plasmid_resolution}"
                      : "--algorithm leiden --metric ani --ani ${params.mge_virus_ani} --qcov ${params.mge_virus_qcov}"
    """
    # 1. identical sequences (either strand) are clustered once and expanded afterwards
    vclust deduplicate -i ${fasta} -o nr.fna -t ${task.cpus}
    n_in=\$(grep -c '^>' ${fasta} || true); n=\$(grep -c '^>' nr.fna || true)
    { echo "vclust \$(vclust --version 2>&1 | tail -1)"; echo "mode ${params.mge_cluster_mode}"
      echo "sequences \$n_in"; echo "unique sequences (deduplicate) \$n"
      echo "prefilter ${pre}"; echo "align ${kmer ? '(skipped: k-mer mode, Kmer-db identities)' : aln}"; echo "cluster ${clu}"; } > ${group}_vclust_version.txt
    if [ "\$n" -lt 2 ]; then          # nothing to compare: every unique sequence is its own cluster
        { printf 'object\\tcluster\\n'; grep '^>' nr.fna | sed 's/^>//; s/[[:space:]].*//' | awk '{print \$0"\\t"NR-1}'; } > raw_clusters.tsv
    else
        # 2. k-mer prefilter (Kmer-db); --max-seqs / --kmers-fraction bound the pairs for large, redundant sets
        vclust prefilter -i nr.fna -o fltr.txt ${pre} -t ${task.cpus}
        # 3. ANI + aligned fraction by LZ-ANI alignment, or (k-mer mode) approximated from the prefilter identities
        if [ "${params.mge_cluster_mode}" = "kmer" ]; then
            vclust_tools.py kmer-ani --fltr fltr.txt --fasta nr.fna --out ani.tsv --ids ani.ids.tsv
        else
            vclust align -i nr.fna -o ani.tsv --filter fltr.txt ${aln} -t ${task.cpus}
        fi
        vclust cluster -i ani.tsv -o raw_clusters.tsv --ids ani.ids.tsv ${clu}
        rm -f fltr.txt
    fi
    # 4. identical copies get the cluster of their retained sequence
    vclust_tools.py expand --clusters raw_clusters.tsv --duplicates nr.fna.duplicates.txt --out ${group}_clusters.tsv
    rm -f nr.fna
    """

    stub:
    """
    { printf 'object\\tcluster\\n'; grep '^>' ${fasta} | sed 's/^>//' | awk '{print \$0"\\t"int((NR-1)/2)}'; } > ${group}_clusters.tsv
    echo 'vclust stub' > ${group}_vclust_version.txt
    """
}

process MGE_CLUSTER_SUMMARY {
    tag "MGE clusters"
    label 'process_single'
    memory { 4.GB * task.attempt }
    publishDir "${params.outdir}/mge_clusters", mode: params.publish_mode

    input:
    path elements
    path genomad_summary
    path ids
    path clusters, stageAs: 'clusters/*'
    path locations          // amr_locations.tsv or [] (AMRFinderPlus disabled)

    output:
    path 'mge_clusters.tsv',        emit: clusters
    path 'mge_cluster_summary.tsv', emit: summary
    path 'mge_length_bins.tsv',     emit: length_bins

    script:
    def loc = locations ? "--locations ${locations}" : ''
    """
    cl=''
    for f in clusters/*_clusters.tsv; do [ -e "\$f" ] && cl="\$cl \$(basename "\$f" _clusters.tsv)=\$f"; done
    mge_clusters.py --elements ${elements} --genomad-summary ${genomad_summary} --ids ${ids} \\
        --clusters \$cl ${loc} --bins '${params.mge_length_bins}' --outdir .
    """

    stub:
    def loc = locations ? "--locations ${locations}" : ''
    """
    cl=''
    for f in clusters/*_clusters.tsv; do [ -e "\$f" ] && cl="\$cl \$(basename "\$f" _clusters.tsv)=\$f"; done
    mge_clusters.py --elements ${elements} --genomad-summary ${genomad_summary} --ids ${ids} \\
        --clusters \$cl ${loc} --bins '${params.mge_length_bins}' --outdir .
    """
}

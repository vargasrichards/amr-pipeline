// ---------------------------------------------------------------------------------------------
// PAN-GWES (Kuronen et al. 2024, Genome Res 34:1081; https://github.com/jurikuronen/PANGWES): phenotype- and
// alignment-free genome-wide epistasis and co-selection scan per species, following the upstream pipeline
// (examples/README.md "Running the PAN-GWES pipeline"):
//
//   PANGWES_BUILD    gfa_parser + unitig_distance v<pangwes_version> from source (bioconda only has 0.x), portable
//                    flags (no -march=native) and static linking where the toolchain allows it.
//                    storeDir: params.pangwes_store/v<version>; runs where the internet is.
//   CUTTLEFISH       compacted de Bruijn graph of all QC-pass assemblies of a species, GFA 1.0 (k = pangwes_k)
//   GFA_PARSER       GFA -> unitigs, pseudo-alignment (SpydrPick input), single-genome-graph edge lists;
//                    STEM.samples.tsv maps pseudo-alignment rows back to samples (bin/pangwes_samples.py)
//   PANGWES_WEIGHTS  optional: SpydrPick sample weights = 1 / PopPUNK lineage size (pangwes_weights)
//   SPYDRPICK        mutual information between unitig presence/absence patterns -> candidate pairs
//   UNITIG_DISTANCE  shortest-path distance of each pair in every genome graph (mean, median, spread)
//   PANGWES_PLOT     upstream gwes_plot.r Manhattan plot(s), mean (and median) distance
//   PANGWES_PAIRS    STEM.gwes_pairs.tsv: top pairs after the same filters, with unitig sequences (bin/pangwes_pairs.py)
//
// One species = one STEM = <species_key>_k<k>; results in outdir/pangwes/<species_key>/.
// ---------------------------------------------------------------------------------------------

include { storeRetryGuard } from './store'

process PANGWES_BUILD {
    tag "PAN-GWES v${version}"
    label 'internet'
    // -stub runs store under stub/ so placeholders never reach a real run
    storeDir { "${params.pangwes_store}/${workflow.stubRun ? 'stub/' : ''}v${version}" }

    input:
    val version

    output:
    path 'pangwes', emit: tools

    script:
    """
    ${storeRetryGuard(task, 'pangwes')}
    git clone --quiet --depth 1 --branch v${version} https://github.com/jurikuronen/PANGWES.git src \\
        || { mkdir -p src && curl -fsSL https://github.com/jurikuronen/PANGWES/archive/refs/tags/v${version}.tar.gz \\
             | tar -xz --strip-components 1 -C src; }
    # upstream builds with -march=native: binaries built on a login node can then crash on older compute nodes
    sed -i 's/-march=native/-march=x86-64-v2 -mtune=generic/' src/mk/flags.mk
    make -C src -j ${task.cpus} LDFLAGS='-pthread -static' > build.log 2>&1 \\
        || { make -C src clean > /dev/null 2>&1; make -C src -j ${task.cpus} LDFLAGS='-pthread -static-libstdc++ -static-libgcc' >> build.log 2>&1; } \\
        || { cat build.log >&2; exit 1; }

    # smoke test on the upstream test graph and queries
    mkdir -p smoke
    src/bin/gfa_parser --gfa-file src/test_data/test_efc_k31.gfa1 --gfa-format 1 --k-mer-length 31 \\
        --output-stem smoke/t --quiet
    src/bin/unitig_distance --unitigs-file smoke/t.unitigs --k-mer-length 31 --sgg-paths-file smoke/t.paths \\
        --queries-file src/test_data/test_efc_k31.queries --queries-one-based --output-stem smoke/t --quiet
    test "\$(wc -l < smoke/t.ud_0_based)" -eq "\$(wc -l < src/test_data/test_efc_k31.queries)"

    mkdir -p pangwes/bin
    cp src/bin/gfa_parser src/bin/unitig_distance pangwes/bin/
    cp -r src/plot_scripts src/LICENSE src/VERSION pangwes/
    { printf 'item\\tversion\\n'
      printf 'PAN-GWES\\tv${version} (https://github.com/jurikuronen/PANGWES)\\n'
      printf 'gfa_parser\\t%s\\n' "\$(pangwes/bin/gfa_parser --version | head -1)"
      printf 'unitig_distance\\t%s\\n' "\$(pangwes/bin/unitig_distance --version | head -1)"; } > pangwes/pangwes_version.txt
    """

    stub:
    """
    ${storeRetryGuard(task, 'pangwes')}
    mkdir -p pangwes/bin pangwes/plot_scripts
    touch pangwes/bin/gfa_parser pangwes/bin/unitig_distance pangwes/plot_scripts/gwes_plot.r
    printf 'item\\tversion\\nPAN-GWES\\tv${version}\\n' > pangwes/pangwes_version.txt
    """
}

process CUTTLEFISH {
    tag "${meta.species} (${meta.n})"
    label 'process_high'
    memory { task.attempt * 1.GB * (16 + meta.n.intdiv(25)) }
    time   { task.attempt * 1.h * (meta.n <= 500 ? 6 : 24) }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }   // one failing species must not stop the run
    maxRetries 2
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode,
               enabled: params.pangwes_keep_gfa as boolean, pattern: '*.gfa1'

    input:
    tuple val(meta), path(genomes, stageAs: 'genomes/*')

    output:
    tuple val(meta), path("${meta.stem}.gfa1"), path('assemblies.txt'), emit: gfa

    script:
    """
    # Cuttlefish keeps many temporary files open
    ulimit -n 4096 2>/dev/null || ulimit -n "\$(ulimit -Hn)" 2>/dev/null || true
    ls -1 genomes/ | sort | sed 's|^|genomes/|' > assemblies.txt
    test "\$(wc -l < assemblies.txt)" -eq ${meta.n}
    mkdir -p cf_tmp
    cuttlefish build --list assemblies.txt --format 1 --kmer-len ${params.pangwes_k} \\
        --threads ${task.cpus} --output ${meta.stem} --work-dir cf_tmp
    rm -rf cf_tmp
    """

    stub:
    """
    ls -1 genomes/ | sort | sed 's|^|genomes/|' > assemblies.txt
    awk '{n=\$0; sub(/.*\\//,"",n); print "P\\tReference:"NR"_Sequence:"n"\\t0+\\t*"}' assemblies.txt > ${meta.stem}.gfa1
    """
}

process GFA_PARSER {
    tag "${meta.species} (${meta.n})"
    label 'process_medium'
    memory { task.attempt * 1.GB * (8 + meta.n.intdiv(100)) }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode,
               pattern: "*.samples.tsv"

    input:
    tuple val(meta), path(gfa), path(assemblies), path(tools)

    output:
    tuple val(meta), path("${meta.stem}.fasta"),                                        emit: fasta
    tuple val(meta), path("${meta.stem}.unitigs"), path("${meta.stem}.paths"),
                     path("${meta.stem}_paths"),                                        emit: graph
    tuple val(meta), path("${meta.stem}.samples.tsv"),                                  emit: samples

    script:
    """
    ${tools}/bin/gfa_parser --gfa-file ${gfa} --gfa-format 1 --k-mer-length ${params.pangwes_k} \\
        --threads ${task.cpus} --output-stem ${meta.stem}
    grep '^>' ${meta.stem}.fasta > headers.txt
    pangwes_samples.py order --list ${assemblies} --headers headers.txt --out ${meta.stem}.samples.tsv
    test "\$(wc -l < ${meta.stem}.paths)" -eq ${meta.n}
    """

    stub:
    """
    mkdir -p ${meta.stem}_paths
    touch ${meta.stem}.unitigs
    awk '{n=\$0; sub(/.*\\//,"",n); print ">"NR"_"n; print "cc"; print "${meta.stem}_paths/"NR".edges" > "${meta.stem}.paths"; print "0 1 FF 60" > "${meta.stem}_paths/"NR".edges"}' ${assemblies} > ${meta.stem}.fasta
    grep '^>' ${meta.stem}.fasta > headers.txt
    pangwes_samples.py order --list ${assemblies} --headers headers.txt --out ${meta.stem}.samples.tsv
    """
}

process PANGWES_WEIGHTS {
    tag "${meta.species}"
    label 'process_single'
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode,
               pattern: "*.sample_weights.tsv"

    input:
    tuple val(meta), path(samples), path(lineages)

    output:
    tuple val(meta), path("${meta.stem}.weights"),            emit: weights
    tuple val(meta), path("${meta.stem}.sample_weights.tsv"), emit: table

    script:
    """
    pangwes_samples.py weights --samples ${samples} --lineages ${lineages} --species '${meta.species}' \\
        --out-prefix ${meta.stem}
    """

    stub:
    """
    pangwes_samples.py weights --samples ${samples} --lineages ${lineages} --species '${meta.species}' \\
        --out-prefix ${meta.stem}
    """
}

process SPYDRPICK {
    tag "${meta.species} (${meta.n})"
    label 'process_high'
    memory { task.attempt * 1.GB * (16 + meta.n.intdiv(50)) }
    time   { task.attempt * 24.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(fasta), path(weights)

    output:
    tuple val(meta), path("*.spydrpick_couplings.1-based.*edges"),    emit: couplings
    tuple val(meta), path("*.spydrpick_couplings.1-based.outliers"),   emit: outliers, optional: true

    script:
    // weights: a non-empty file -> --sample-weights; pangwes_weights 'none' -> no reweighting; else SpydrPick's own
    def reweight = params.pangwes_weights == 'none' ? '--no-sample-reweighting' : ''
    """
    W='${reweight}'
    if [ -s '${weights}' ] && [ -f '${weights}' ]; then W="--sample-weights ${weights}"; fi
    SpydrPick --alignmentfile ${fasta} --maf-threshold ${params.pangwes_maf} \\
        --mi-values ${params.pangwes_mi_values} \$W --threads ${task.cpus} --verbose ${params.pangwes_spydrpick_args}
    """

    stub:
    """
    printf '1 2 0 1 0.5\\n' > ${meta.stem}.stub.spydrpick_couplings.1-based.1edges
    """
}

process UNITIG_DISTANCE {
    tag "${meta.species} (${meta.n})"
    label 'process_high'
    memory { task.attempt * 32.GB }
    time   { task.attempt * 24.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(unitigs), path(paths), path(paths_dir), path(couplings), path(tools)

    output:
    tuple val(meta), path("${meta.stem}.ud_0_based"), emit: distances

    script:
    // median distances have their own memory budget: leave headroom for the graphs
    def mem    = Math.max(1, (task.memory.toGiga() * 0.6) as long)
    def median = params.pangwes_median ? "--memory ${mem}G" : '--no-median-distance'
    """
    ${tools}/bin/unitig_distance --unitigs-file ${unitigs} --k-mer-length ${params.pangwes_k} \\
        --sgg-paths-file ${paths} --queries-file ${couplings} --queries-one-based \\
        --threads ${task.cpus} ${median} --output-stem ${meta.stem}
    """

    stub:
    """
    printf '0 1 5000 1 0.5 5 0 5000 5000 5000\\n' > ${meta.stem}.ud_0_based
    """
}

process PANGWES_PLOT {
    tag "${meta.species}"
    label 'process_low'
    memory { 8.GB * task.attempt }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(ud), path(tools)

    output:
    tuple val(meta), path("${meta.stem}_gwes_*.png"), emit: plots, optional: true

    script:
    def min_count = pangwesMinCount(meta.n)
    """
    # upstream gwes_plot.r; it stops when no pair passes its filters (small or uniform data sets)
    Rscript ${tools}/plot_scripts/gwes_plot.r ${ud} ${meta.stem}_gwes_mean_distance.png ${min_count} 0 \\
        || echo "gwes_plot.r (mean distance) drew no plot" >&2
    if [ "${params.pangwes_median}" = "true" ]; then
        Rscript ${tools}/plot_scripts/gwes_plot.r ${ud} ${meta.stem}_gwes_median_distance.png ${min_count} 1 \\
            || echo "gwes_plot.r (median distance) drew no plot" >&2
    fi
    """

    stub:
    """
    touch ${meta.stem}_gwes_mean_distance.png
    """
}

process PANGWES_PAIRS {
    tag "${meta.species}"
    label 'process_single'
    memory { 4.GB * task.attempt }
    publishDir path: { "${params.outdir}/pangwes/${meta.skey}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(ud), path(unitigs)

    output:
    tuple val(meta), path("${meta.stem}.gwes_pairs.tsv"), emit: pairs

    script:
    def median = params.pangwes_median ? '--median' : ''
    """
    pangwes_pairs.py --ud ${ud} --unitigs ${unitigs} --n-sgg ${meta.n} --min-count ${pangwesMinCount(meta.n)} \\
        --rsd-max ${params.pangwes_rsd_max} --max-pairs ${params.pangwes_max_pairs} \\
        --ld-distance ${params.pangwes_ld_distance} ${median} --species '${meta.species}' --out ${meta.stem}.gwes_pairs.tsv
    """

    stub:
    """
    pangwes_pairs.py --ud ${ud} --unitigs ${unitigs} --n-sgg ${meta.n} --min-count 1 \\
        --species '${meta.species}' --out ${meta.stem}.gwes_pairs.tsv
    """
}

// upstream filter: keep pairs connected in >= pangwes_min_sgg_frac (5 %) of the genome graphs
def pangwesMinCount(n) {
    return Math.max(1, Math.ceil(n * (params.pangwes_min_sgg_frac as double)) as int)
}

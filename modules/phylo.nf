// ---------------------------------------------------------------------------------------------
// Recombination-aware phylogeny per lineage cluster and phylogenetic analysis of resistance:
//
//   PHYLO_SUBSAMPLE  genomes per PopPUNK cluster for ClonalFrame2 (bin/phylo_subsample.py): a Bayesian MCMC
//                    over trees takes a few dozen genomes, so each cluster is capped at phylo_max_genomes
//                    (seeded; the cluster reference is kept; with phylo_by_project the slots are shared
//                    between sample projects, see docs/CONTRACT.md "Sample projects")
//   SKA_ALIGN        (modules/gubbins.nf, reused) reference-mapped alignment of the subsampled cluster
//   CF2_BUILD        ClonalFrame2 v<clonalframe_version> from source (no conda/bioconda package exists);
//                    storeDir: params.clonalframe_store/v<version>
//   CLONALFRAME2     Bayesian phylogeny accounting for recombination (Didelot & Falush 2007) -> MCMC JSON
//   CF2_SUMMARY      bin/cf2_summary.R: medoid tree (point estimate of the clonal genealogy) + rho/delta/nu/(r/m)
//   PHYLOAMR_LIB     corHMM (CRAN, pinned) + phyloAMR + BactDating + mlesky (GitHub commits) in one R
//                    library; storeDir
//   SKYGRID          mlesky skygrid: the effective population size of each lineage through time
//   TREE_STRUCTURE   bin/tree_structure.R: population structure within a lineage, by treestructure
//                    (Volz et al. 2020: a coalescent test for structure, with a false discovery rate)
//                    and by cod (coalescent odds along the tree, cut into clusters)
//   PHYLOAMR_TRAITS  bin/phyloamr_traits.R: per-genome resistant/susceptible states from the CONTRACT tables
//                    (laboratory phenotype where known, else the genotype prediction; docs/MARKERS.md)
//   PHYLOAMR         bin/run_phyloamr.R: corHMM ancestral state reconstruction per cluster x antibiotic ->
//                    transitions (gain/loss/continuation) and episodes of emergence (singletons) and spread
//                    (phylogenetic clusters), per Gontjes et al. 2025 (J Infect Dis, jiaf478)
//   COLLATE_PHYLO    the per-cluster tables concatenated into outdir/phylo/
//
// Results: outdir/phylo/<cluster>/ (alignment, CF2 JSON, medoid tree) and outdir/phylo/*.tsv (collated).
// ---------------------------------------------------------------------------------------------

include { storeRetryGuard } from './store'

process PHYLO_SUBSAMPLE {
    tag "phylo subsample"
    label 'process_single'
    publishDir "${params.outdir}/phylo", mode: params.publish_mode

    input:
    path membership                 // membership.csv from MAKE_CLUSTERS
    path candidates                 // discover/candidates.tsv or [] (no sample projects)

    output:
    path 'phylo_membership.csv', emit: membership
    path 'phylo_clusters.tsv',   emit: clusters

    script:
    def cand = candidates ? "--candidates ${candidates}" : ''
    """
    phylo_subsample.py --membership ${membership} ${cand} \\
        --max-size ${params.phylo_max_genomes} --min-size ${params.phylo_min_genomes} \\
        --seed ${params.sample_seed} --by-project ${params.phylo_by_project}
    """

    stub:
    """
    phylo_subsample.py --membership ${membership} --max-size ${params.phylo_max_genomes} \\
        --min-size ${params.phylo_min_genomes} --seed ${params.sample_seed}
    """
}

process CF2_BUILD {
    tag "ClonalFrame2 v${version}"
    label 'internet'
    // -stub runs store under stub/ so placeholders never reach a real run
    storeDir { "${params.clonalframe_store}/${workflow.stubRun ? 'stub/' : ''}v${version}" }
    conda 'conda-forge::cxx-compiler conda-forge::make conda-forge::cmake conda-forge::git conda-forge::curl'

    input:
    val version

    output:
    path 'clonalframe2', emit: tools

    script:
    """
    ${storeRetryGuard(task, 'clonalframe2')}
    git clone --quiet --depth 1 --branch v${version} https://github.com/xavierdidelot/ClonalFrame2.git src \\
        || { mkdir -p src && curl -fsSL https://github.com/xavierdidelot/ClonalFrame2/archive/refs/tags/v${version}.tar.gz \\
             | tar -xz --strip-components 1 -C src; }
    # upstream recommends OpenMP; fall back to the serial build when the toolchain has no OpenMP runtime
    CXXBIN=g++
    if [ -n "\$CXX" ] && command -v "\$CXX" > /dev/null 2>&1; then CXXBIN="\$CXX"; fi
    ( cd src && \\\\
      ( "\$CXXBIN" -fopenmp -std=c++17 -O3 src/*.cpp -o ClonalFrame2 2> build.log \\\\
        || "\$CXXBIN" -std=c++17 -O3 src/*.cpp -o ClonalFrame2 >> build.log 2>&1 ) ) \\\\
        || { cat src/build.log >&2; exit 1; }

    # smoke test: a tiny simulated dataset through the same code path as a real run
    src/ClonalFrame2 -S 5,2000,0.05,500,0.01,1e-4,1e-4 -x 200 -s 1 -o smoke.json > smoke.log 2>&1 \\
        || { cat smoke.log >&2; exit 1; }
    grep -q '"iterations"' smoke.json || { echo 'ClonalFrame2 smoke test produced no iterations' >&2; exit 1; }

    mkdir -p clonalframe2/bin
    cp src/ClonalFrame2 clonalframe2/bin/
    printf 'ClonalFrame2\\tv%s\\thttps://github.com/xavierdidelot/ClonalFrame2\\n' '${version}' > clonalframe2/provenance.tsv
    """

    stub:
    """
    ${storeRetryGuard(task, 'clonalframe2')}
    mkdir -p clonalframe2/bin
    printf '#!/bin/sh\\nexit 0\\n' > clonalframe2/bin/ClonalFrame2
    chmod +x clonalframe2/bin/ClonalFrame2
    printf 'ClonalFrame2\\tstub\\tstub\\n' > clonalframe2/provenance.tsv
    """
}

process CLONALFRAME2 {
    tag "${meta.id} (${meta.n})"
    label 'process_medium'
    memory { task.attempt * 1.GB * (4 + meta.n.intdiv(10)) }
    time   { task.attempt * 4.h * (meta.n <= 25 ? 1 : (meta.n <= 50 ? 3 : 6)) }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }   // one failing cluster must not stop the run
    maxRetries 2
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(aln)
    path tools

    output:
    tuple val(meta), path("${meta.id}.cf2.json"), emit: json
    path "${meta.id}.cf2.log",                    emit: log

    script:
    def seed = params.clonalframe_seed ?: params.sample_seed
    """
    ${tools}/bin/ClonalFrame2 -i ${aln} -o ${meta.id}.cf2.json \\
        -x ${params.clonalframe_iterations} -s ${seed} -c ${task.cpus} ${params.clonalframe_args} \\
        > ${meta.id}.cf2.log 2>&1 || { cat ${meta.id}.cf2.log >&2; exit 1; }
    grep -q '"iterations"' ${meta.id}.cf2.json || { echo 'ClonalFrame2 wrote no iterations' >&2; exit 1; }
    """

    stub:
    """
    printf '{"command":"stub","iterations":[{"tree":"(a:0.1,b:0.1);","rho":0.1,"delta":500,"nu":0.05,"sum_bra_len":0.2,"likelihood":-1}]}\\n' > ${meta.id}.cf2.json
    echo stub > ${meta.id}.cf2.log
    """
}

process CF2_SUMMARY {
    tag "${meta.id}"
    label 'process_single'
    memory { 4.GB * task.attempt }
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(json)

    output:
    tuple val(meta), path("${meta.id}.medoid.nwk"), emit: tree
    path "${meta.id}.node_support.tsv",             emit: support
    path "${meta.id}.cf2_params.tsv",               emit: params

    script:
    """
    cf2_summary.R --json ${json} --cluster ${meta.id} --stem ${meta.id} \\
        --burnin ${params.clonalframe_burnin} --metric ${params.clonalframe_tree_metric}
    """

    stub:
    """
    echo '(a:0.1,b:0.1);' > ${meta.id}.medoid.nwk
    printf 'cluster\\tnode\\tis_root\\tn_trees\\tsupport\\n${meta.id}\\t3\\t1\\t1\\t1\\n' > ${meta.id}.node_support.tsv
    printf 'cluster\\tparameter\\tmean\\tlower\\tupper\\tn_iterations\\tburnin\\tn_tips\\tmedoid_iteration\\n${meta.id}\\tr/m\\t1\\t0.5\\t2\\t1\\t0.5\\t2\\t1\\n' > ${meta.id}.cf2_params.tsv
    """
}

process PHYLOAMR_LIB {
    tag "phyloAMR ${params.phyloamr_version}"
    label 'internet'
    storeDir { "${params.phyloamr_store}/${workflow.stubRun ? 'stub/' : ''}${params.phyloamr_version}_corHMM${params.corhmm_version}_BactDating${params.bactdating_version.take(7)}_mlesky${params.mlesky_version.take(7)}_treestructure${params.treestructure_version}_cod${params.cod_version.take(7)}" }
    // BactDating has compiled code, so this library needs a C++ toolchain to build it
    // treestructure has Rcpp code; cod needs Matrix, mgcv and glue at run time
    conda 'conda-forge::cxx-compiler conda-forge::r-rcpp conda-forge::r-coda conda-forge::r-rlang conda-forge::r-matrix conda-forge::r-mgcv conda-forge::r-glue'

    output:
    path 'phyloamr_lib', emit: lib

    script:
    """
    ${storeRetryGuard(task, 'phyloamr_lib')}
    mkdir -p phyloamr_lib
    Rscript -e '
      lib <- normalizePath("phyloamr_lib")
      .libPaths(c(lib, .libPaths()))
      options(repos = c(CRAN = "https://cloud.r-project.org"))
      # corHMM from CRAN: the GitHub version needs RTMB and other packages that have no conda build
      remotes::install_version("corHMM", version = "${params.corhmm_version}", lib = lib, upgrade = "never",
                               dependencies = FALSE, type = "source")
      remotes::install_github("kylegontjes/phyloAMR", ref = "${params.phyloamr_version}", lib = lib,
                              upgrade = "never", dependencies = FALSE, build_vignettes = FALSE)
      # BactDating (Didelot et al. 2018): the calendar-time axis and its credible intervals
      remotes::install_github("xavierdidelot/BactDating", ref = "${params.bactdating_version}", lib = lib,
                              upgrade = "never", dependencies = FALSE, build_vignettes = FALSE)
      # mlesky (Volz & Didelot 2020): the effective population size through time of each lineage
      remotes::install_github("emvolz-phylodynamics/mlesky", ref = "${params.mlesky_version}", lib = lib,
                              upgrade = "never", dependencies = FALSE, build_vignettes = FALSE)
      # treestructure (Volz et al. 2020): a coalescent test for population structure within a lineage
      remotes::install_version("treestructure", version = "${params.treestructure_version}", lib = lib,
                               upgrade = "never", dependencies = FALSE, type = "source")
      # cod (Volz): coalescent odds along the tree, and the clusters cut from them
      remotes::install_github("emvolz/cod", ref = "${params.cod_version}", lib = lib,
                              upgrade = "never", dependencies = FALSE, build_vignettes = FALSE)
      suppressPackageStartupMessages({ library(phyloAMR); library(BactDating); library(mlesky)
                                       library(treestructure); library(cod) })
      writeLines(c(paste0("phyloAMR\\t${params.phyloamr_version}\\t", packageVersion("phyloAMR")),
                   paste0("corHMM\\tCRAN\\t", packageVersion("corHMM")),
                   paste0("BactDating\\t${params.bactdating_version}\\t", packageVersion("BactDating")),
                   paste0("mlesky\\t${params.mlesky_version}\\t", packageVersion("mlesky")),
                   paste0("treestructure\\tCRAN\\t", packageVersion("treestructure")),
                   paste0("cod\\t${params.cod_version}\\t", packageVersion("cod"))),
                 file.path(lib, "provenance.tsv"))'
    """

    stub:
    """
    ${storeRetryGuard(task, 'phyloamr_lib')}
    mkdir -p phyloamr_lib
    printf 'phyloAMR\\tstub\\tstub\\n' > phyloamr_lib/provenance.tsv
    """
}

process PHYLOAMR_TRAITS {
    tag "phyloAMR traits"
    label 'process_single'
    memory { 8.GB * task.attempt }
    publishDir "${params.outdir}/phylo", mode: params.publish_mode

    input:
    path tables, stageAs: 'tables/*'
    path amrplots

    output:
    path 'phyloamr_traits.tsv',        emit: traits
    path 'phyloamr_trait_summary.tsv', emit: summary

    script:
    def drugs = params.phylo_drugs ? "--drugs '${params.phylo_drugs}'" : ''
    """
    phyloamr_traits.R --outdir tables --amrplots-dir ${amrplots} --source '${params.phylo_trait_source}' \\
        --intermediate ${params.phylo_intermediate} ${drugs}
    """

    stub:
    """
    printf 'sample\\tdrug\\tstate\\tbasis\\tsource\\n' > phyloamr_traits.tsv
    printf 'drug\\tn\\tn_resistant\\tn_lab\\tpct_resistant\\n' > phyloamr_trait_summary.tsv
    """
}

process PHYLOAMR {
    tag "${meta.id}"
    label 'process_medium'
    memory { 8.GB * task.attempt }
    time   { task.attempt * 8.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(tree)
    path traits
    path lib

    output:
    path "${meta.id}.phyloamr_transitions.tsv",   emit: transitions
    path "${meta.id}.phyloamr_clusters.tsv",      emit: clusters
    path "${meta.id}.phyloamr_cluster_stats.tsv", emit: cluster_stats
    path "${meta.id}.phyloamr_states.tsv",        emit: states
    path "${meta.id}.phyloamr.log",               emit: log

    script:
    def drugs = params.phylo_drugs ? "--drugs '${params.phylo_drugs}'" : ''
    """
    R_LIBS_SITE="\$PWD/${lib}"
    export R_LIBS_SITE
    run_phyloamr.R --tree ${tree} --traits ${traits} --cluster ${meta.id} --stem ${meta.id} \\
        --model ${params.phyloamr_model} --node-states ${params.phyloamr_node_states} \\
        --min-tips ${params.phyloamr_min_tips} --min-state ${params.phyloamr_min_state} ${drugs} \\
        2> ${meta.id}.phyloamr.log || { cat ${meta.id}.phyloamr.log >&2; exit 1; }
    cat ${meta.id}.phyloamr.log >&2
    """

    stub:
    """
    printf 'cluster\\tdrug\\tstatus\\tn_tips\\tn_resistant\\n${meta.id}\\tpenicillin\\tok\\t2\\t1\\n' > ${meta.id}.phyloamr_transitions.tsv
    printf 'cluster\\tdrug\\ttip_name\\tasr_cluster\\n${meta.id}\\tpenicillin\\ta\\tsingleton\\n' > ${meta.id}.phyloamr_clusters.tsv
    printf 'cluster\\tdrug\\tpresent\\tsingletons\\tclusters\\n${meta.id}\\tpenicillin\\t1\\t1\\t0\\n' > ${meta.id}.phyloamr_cluster_stats.tsv
    printf 'cluster\\tdrug\\tparent\\tchild\\tparent_value\\tchild_value\\n${meta.id}\\tpenicillin\\t3\\t1\\t0\\t1\\n' > ${meta.id}.phyloamr_states.tsv
    echo stub > ${meta.id}.phyloamr.log
    """
}

process BACTDATE {
    tag "${meta.id}"
    label 'process_single'
    memory { 4.GB * task.attempt }
    time   { task.attempt * 4.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(tree), path(aln)
    path metadata
    path lib

    output:
    tuple val(meta), path("${meta.id}.dated.nwk"), emit: tree,  optional: true
    tuple val(meta), path("${meta.id}.node_dates.tsv"), emit: nodes, optional: true
    path "${meta.id}.dating.tsv",                  emit: params, optional: true
    path "${meta.id}.dating.log",                  emit: log

    script:
    def seed = params.dating_seed ?: params.sample_seed
    """
    R_LIBS_SITE="\$PWD/${lib}"
    export R_LIBS_SITE
    date_tree.R --tree ${tree} --alignment ${aln} --metadata ${metadata} --cluster ${meta.id} \\
        --stem ${meta.id} --iterations ${params.dating_iterations} --model ${params.dating_model} \\
        --min-dates ${params.dating_min_dates} --seed ${seed} \\
        2> ${meta.id}.dating.log || { cat ${meta.id}.dating.log >&2; exit 1; }
    cat ${meta.id}.dating.log >&2
    """

    stub:
    """
    printf '(a:1,b:1);\\n' > ${meta.id}.dated.nwk
    printf 'cluster\\tnode\\tlabel\\tis_tip\\tdate\\tlower\\tupper\\n${meta.id}\\t1\\ta\\t1\\t2020\\t2020\\t2020\\n' > ${meta.id}.node_dates.tsv
    printf 'cluster\\tparameter\\tvalue\\n${meta.id}\\troot_date\\t2019\\n' > ${meta.id}.dating.tsv
    echo stub > ${meta.id}.dating.log
    """
}

process SKYGRID {
    tag "${meta.id}"
    label 'process_single'
    cpus   { Math.min(4, params.max_cpus as int) }
    memory { 4.GB * task.attempt }
    time   { task.attempt * 4.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(tree), path(dates)
    path lib

    output:
    path "${meta.id}.ne.tsv", emit: ne, optional: true
    path "${meta.id}.ne.log", emit: log

    script:
    def seed = params.dating_seed ?: params.sample_seed
    """
    R_LIBS_SITE="\$PWD/${lib}"
    export R_LIBS_SITE
    ne_history.R --tree ${tree} --dates ${dates} --cluster ${meta.id} --stem ${meta.id} \\
        --res ${params.ne_res} --tau ${params.ne_tau} --boot ${params.ne_boot} \\
        --min-tips ${params.ne_min_tips} --ncpu ${task.cpus} --seed ${seed} \\
        2> ${meta.id}.ne.log || { cat ${meta.id}.ne.log >&2; exit 1; }
    cat ${meta.id}.ne.log >&2
    """

    stub:
    """
    printf 'cluster\\ttime\\tne\\tlower\\tupper\\ttau\\tres\\tn_tips\\tboot\\n${meta.id}\\t2020\\t10\\t5\\t20\\t1\\t5\\t20\\t0\\n' > ${meta.id}.ne.tsv
    echo stub > ${meta.id}.ne.log
    """
}

process TREE_STRUCTURE {
    tag "${meta.id}"
    label 'process_single'
    cpus   { Math.min(4, params.max_cpus as int) }
    memory { 4.GB * task.attempt }
    time   { task.attempt * 2.h }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }   // one failing lineage must not stop the run
    maxRetries 2
    publishDir path: { "${params.outdir}/phylo/${meta.id}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(tree)
    path lib

    output:
    path "${meta.id}.structure.tsv",         emit: structure, optional: true
    path "${meta.id}.structure_summary.tsv", emit: summary,   optional: true
    path "${meta.id}.structure.log",         emit: log

    script:
    def seed = params.dating_seed ?: params.sample_seed
    """
    R_LIBS_SITE="\$PWD/${lib}"
    export R_LIBS_SITE
    tree_structure.R --tree ${tree} --cluster ${meta.id} --stem ${meta.id} \\
        --methods ${params.structure_methods} --fdr ${params.structure_fdr} \\
        --min-clade ${params.structure_min_clade} --min-tips ${params.structure_min_tips} \\
        --cod-method ${params.structure_cod_method} --cod-threshold ${params.structure_cod_threshold} \\
        --ncpu ${task.cpus} --seed ${seed} \\
        2> ${meta.id}.structure.log || { cat ${meta.id}.structure.log >&2; exit 1; }
    cat ${meta.id}.structure.log >&2
    """

    stub:
    """
    printf 'cluster\\tmethod\\tsample\\tstructure_cluster\\tpartition\\tpsi\\n${meta.id}\\ttreestructure\\ta\\t1\\t1\\t\\n' > ${meta.id}.structure.tsv
    printf 'cluster\\tn_tips\\tmethods\\tts_clusters\\tts_global_p\\tts_fdr\\tts_min_clade\\tcod_clusters\\tcod_neff\\tcod_ch\\tcod_method\\tari\\n${meta.id}\\t2\\ttreestructure\\t1\\t1\\t0.05\\t5\\t\\t\\t\\t\\t\\n' > ${meta.id}.structure_summary.tsv
    echo stub > ${meta.id}.structure.log
    """
}

process COLLATE_PHYLO {
    tag "phylo tables"
    label 'process_single'
    publishDir "${params.outdir}/phylo", mode: params.publish_mode

    input:
    path parts, stageAs: 'parts/*'
    val name                        // output file name, e.g. phyloamr_transitions.tsv

    output:
    path "${name}", emit: table

    script:
    """
    # concatenate the per-cluster tables, keeping one header (files may differ in column set: union, empty padded)
    collate_tsv.py --out ${name} parts/*
    """

    stub:
    """
    collate_tsv.py --out ${name} parts/*
    """
}

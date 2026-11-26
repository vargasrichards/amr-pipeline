// ---------------------------------------------------------------------------------------------
// nf-core/funcscan launched as a nested Nextflow run from the head job (executor local, 1 cpu).
// It starts as soon as QC finishes and runs CONCURRENTLY with PopPUNK/Gubbins; its own tasks go to
// SLURM via conf/funcscan_hpc.config (right-sized resources + job arrays for 10^4 samples).
// A fixed launch dir + -resume means a relaunch resumes funcscan where it stopped.
// ---------------------------------------------------------------------------------------------

process FUNCSCAN {
    tag "nf-core/funcscan ${params.funcscan_version}"
    executor 'local'
    cpus 1
    memory '1 GB'
    time '14d'
    cache 'deep'
    publishDir "${params.outdir}/funcscan_run", mode: params.publish_mode

    input:
    path samplesheet
    path template, stageAs: 'template_params.yaml'
    path fs_config, stageAs: 'funcscan_hpc.config'

    output:
    path 'funcscan_params.yaml', emit: params_file
    path 'funcscan.log',         emit: log
    path samplesheet,            emit: samplesheet

    script:
    def launch = file(params.funcscan_launchdir ?: "${params.outdir}/funcscan_launch").toAbsolutePath()
    def fsout  = file("${params.outdir}/funcscan").toAbsolutePath()
    """
    mkdir -p '${launch}'
    cp ${samplesheet} '${launch}/funcscan_samplesheet.csv'
    cp funcscan_hpc.config '${launch}/funcscan_hpc.config'
    { cat template_params.yaml; printf '\\ninput: "%s"\\noutdir: "%s"\\n' '${launch}/funcscan_samplesheet.csv' '${fsout}'; } > funcscan_params.yaml
    cp funcscan_params.yaml '${launch}/funcscan_params.yaml'
    cd '${launch}'
    nextflow run nf-core/funcscan -r ${params.funcscan_version} \\
        -profile ${params.funcscan_profile} \\
        -params-file funcscan_params.yaml \\
        -c funcscan_hpc.config \\
        -work-dir '${launch}/work' \\
        -resume -ansi-log false > "\$OLDPWD/funcscan.log" 2>&1 || { tail -n 60 "\$OLDPWD/funcscan.log" >&2; exit 1; }
    """

    stub:
    """
    cp template_params.yaml funcscan_params.yaml
    echo "stub: would run nf-core/funcscan -r ${params.funcscan_version} on \$(( \$(wc -l < ${samplesheet}) - 1 )) samples" > funcscan.log
    """
}

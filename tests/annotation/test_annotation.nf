// Test workflow for the annotation track: runs the ANNOTATION subworkflow (modules/collate.nf) on the genomes
// listed in params.test_qc_pass (columns sample, species, species_key) found as <sample>.fna.gz in
// params.test_genome_dir.  Use with -c tests/annotation/test.config (+ real.config for a real run, or -stub).
include { ANNOTATION } from '../../modules/collate'

workflow {
    ch_qc_pass = channel.fromPath(params.test_qc_pass, checkIfExists: true)   // queue channel, like QC_SUMMARY.out.pass
    ch_genomes = channel.fromPath(params.test_qc_pass)
        .splitCsv(header: true, sep: '\t')
        .map { r -> tuple([id: r.sample, species: r.species, skey: r.species_key],
                          file("${params.test_genome_dir}/${r.sample}.fna.gz", checkIfExists: true)) }
    ANNOTATION(ch_genomes, ch_qc_pass)
}

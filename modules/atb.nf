// ---------------------------------------------------------------------------------------------
// AllTheBacteria (ATB) as an extra genome source, through atb-cli (https://allthebacteria.github.io/atb-cli/).
// On with `sources` containing atb (e.g. 'ncbi,bvbrc,atb'); species mode only. docs/CONTRACT.md "AllTheBacteria".
//   ATB_QUERY     `atb fetch` the metadata tables once into params.atb_data_dir (parquet + SQLite index, ~1-3 GB;
//                 skipped when present), then `atb query --species --has-assembly [--hq-only]` ->
//                 atb_genomes.tsv (bin/atb_genomes.py normalise: GTDB suffixes removed, CheckM2, N50, MLST,
//                 country, collection date). DISCOVER tiers these with the same rules as NCBI assemblies.
//   ATB_DOWNLOAD  selected_atb.tsv -> <genome_store>/genomes/<BioSample>.fna.gz (resumable, gzip-checked, reused
//                 across runs) + atb_manifest.tsv / atb_metadata.tsv, merged into the NCBI manifest and metadata.
// ATB assemblies are short-read Shovill drafts (assembly level Contig): with the default
// assembly_levels = 'complete,chromosome' none is selected. Add contig to assembly_levels to use them.
// ---------------------------------------------------------------------------------------------

process ATB_QUERY {
    tag "${species}"
    label 'internet'
    label 'process_single'
    publishDir "${params.outdir}/discover", mode: params.publish_mode, pattern: 'atb_genomes.tsv'

    input:
    val species

    output:
    path 'atb_genomes.tsv', emit: table
    path 'atb_query.log',   emit: log

    script:
    def data = file(params.atb_data_dir.toString()).toAbsolutePath()
    def hq   = params.atb_hq_only.toString() == 'true' ? '--hq-only' : ''
    """
    ATB=${params.atb_bin}
    command -v "\$ATB" > /dev/null || { echo "atb-cli not found ('${params.atb_bin}'): install it (https://allthebacteria.github.io/atb-cli/getting-started/installation/) or set atb_bin" >&2; exit 1; }
    mkdir -p '${data}'
    { "\$ATB" version; echo "data_dir ${data}"; } > atb_query.log 2>&1 || true
    # metadata tables + query index: downloaded once, reused by later runs (atb fetch skips tables that exist)
    "\$ATB" fetch --data-dir '${data}' --tables '${params.atb_tables}' --yes >> atb_query.log 2>&1
    "\$ATB" query --data-dir '${data}' --species '${species}' --has-assembly ${hq} \\
        --columns ${params.atb_columns} --format tsv -o atb_query.tsv 2>> atb_query.log
    atb_genomes.py normalise atb_query.tsv atb_genomes.tsv
    rm -f atb_query.tsv
    """

    stub:
    """
    atb_genomes.py stub atb_genomes.tsv --species '${species}'
    echo stub > atb_query.log
    """
}

process ATB_DOWNLOAD {
    tag "AllTheBacteria assemblies"
    label 'internet'
    label 'process_single'
    cache false        // re-checks the store on every launch (seconds when complete), like FETCH_DOWNLOAD
    publishDir "${params.outdir}/fetch", mode: params.publish_mode, pattern: '{atb_manifest.tsv,atb_download_summary.txt}'

    input:
    path selected      // discover/selected_atb.tsv (sample, url)
    path table         // discover/atb_genomes.tsv
    val store

    output:
    path 'atb_manifest.tsv',         emit: manifest
    path 'atb_metadata.tsv',         emit: metadata
    path 'atb_download_summary.txt', emit: summary

    script:
    def fail = params.fail_on_download_error ? '--fail-on-error' : ''
    """
    atb_genomes.py download --selected ${selected} --table ${table} --store '${store}' \\
        --threads ${params.atb_download_threads} ${fail}
    """

    stub:
    """
    atb_genomes.py download --selected ${selected} --table ${table} --store '${store}' --stub
    """
}

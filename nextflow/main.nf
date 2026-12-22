#!/usr/bin/env nextflow
/*
 * Thin Nextflow orchestration around the Python CLI ("pipeline.py genomes ...").
 * The Python modules stay the single implementation; Nextflow adds scheduling, per-repository
 * parallelism, resumability (-resume) and container support (Docker / Apptainer).
 *
 *   discover (one task per repository) -> merge + dedup + report -> download (one task per shard) -> verify
 */
nextflow.enable.dsl = 2

params.config        = null          // optional YAML (same file the CLI uses)
params.organism      = null          // "Acinetobacter baumannii,Klebsiella pneumoniae"
params.taxid         = null          // "470,573"
params.repositories  = 'ncbi_virus,ncbi_datasets,pathoplexus,bvbrc,ena,ncbi_sra,ddbj'
params.data_types    = 'genome'      // genome,assembly,raw_reads
params.countries     = null
params.continents    = null
params.regions       = null
params.collection_start = null
params.collection_end   = null
params.library_strategy = null
params.platform      = null
params.max_results   = null
params.outdir        = (System.getenv('PIPELINE_OUTPUT_DIR') ?: "${projectDir.parent.parent}/pipeline_output") + '/nextflow'   // outside the repository
params.download      = false         // false: metadata only. true: also download (preferred representatives)
params.shards        = 4             // download parallelism across tasks
params.extra         = ''            // any further CLI flags, e.g. "--host Homo sapiens --refseq-only"

def csv(v) { v ? v.toString().split(',').collect { it.trim() }.findAll { it } : [] }
def flags(opt, v) { csv(v).collect { "${opt} '${it}'" }.join(' ') }

process DISCOVER {
    tag "$repo"
    publishDir "${params.outdir}/discovery/${repo}", mode: 'copy'
    input:  val repo
    output: tuple val(repo), path("out/metadata/standardized_metadata.tsv"), path("out/reports/retrieval_summary.json")
    script:
    def dt = (repo.toLowerCase() in ['reads', 'ena', 'ncbi_sra', 'ddbj']) ? 'raw_reads' : params.data_types.split(',').findAll { it != 'raw_reads' }.join(',')
    """
    python ${projectDir}/../pipeline.py genomes \\
        ${params.config ? "--config ${params.config}" : ''} \\
        ${flags('--organism', params.organism)} ${flags('--taxid', params.taxid)} \\
        ${flags('--country', params.countries)} ${flags('--continent', params.continents)} ${flags('--region', params.regions)} \\
        ${flags('--data-type', dt)} --repository ${repo} \\
        ${params.collection_start ? "--collection-start ${params.collection_start}" : ''} \\
        ${params.collection_end ? "--collection-end ${params.collection_end}" : ''} \\
        ${flags('--library-strategy', params.library_strategy)} ${flags('--platform', params.platform)} \\
        ${params.max_results ? "--max-results ${params.max_results}" : ''} ${params.extra} \\
        --metadata-only --output-dir out
    """
}

process MERGE_DEDUP_REPORT {
    publishDir "${params.outdir}/merged", mode: 'copy'
    input:  path tables
    output: path "merged_metadata.tsv", emit: merged
            path "duplicate_groups.tsv"
            path "merge_summary.json"
    script:
    """
    python ${projectDir}/merge_dedup.py ${tables} --out-prefix .
    """
}

process SHARD {
    input:  path merged
    output: path "shard_*.txt"
    script:
    """
    python ${projectDir}/merge_dedup.py --shard ${merged} --n ${params.shards}
    """
}

process DOWNLOAD {
    tag "${shard.simpleName}"
    publishDir "${params.outdir}/downloads/${shard.simpleName}", mode: 'copy', pattern: "out/reports/*"
    input:  path shard
    output: path "out/reports/*", emit: reports
            path "out/**", emit: data
    script:
    // shard lines: repository<TAB>accession ; the same search is repeated and narrowed with --accession
    """
    ACCS=\$(cut -f2 ${shard} | sed "s/^/--accession /" | tr '\\n' ' ')
    python ${projectDir}/../pipeline.py genomes \\
        ${params.config ? "--config ${params.config}" : ''} \\
        ${flags('--organism', params.organism)} ${flags('--taxid', params.taxid)} \\
        ${flags('--country', params.countries)} ${flags('--continent', params.continents)} ${flags('--region', params.regions)} \\
        ${flags('--data-type', params.data_types)} ${flags('--repository', params.repositories)} \\
        ${params.extra} \$ACCS --yes --output-dir out
    """
}

workflow {
    repos = Channel.fromList(csv(params.repositories))
    discovered = DISCOVER(repos)
    merged = MERGE_DEDUP_REPORT(discovered.map { it[1] }.collect())
    if (params.download) {
        SHARD(merged.merged) | flatten | DOWNLOAD
    }
}

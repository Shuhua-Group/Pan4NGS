process EVIDENCE_BAM {
    tag "$id"
    publishDir "${params.outdir}/germline/alignments/${id}", mode:'copy', pattern:'*.{bam,bai,json,txt}'
    input:
    tuple val(id), val(input_sex), path(r1), path(r2), path(gbz), path(dist), path(mini), path(gam)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(id), val(input_sex), path("${id}.germline.bam"), path("${id}.germline.bam.bai"), emit: alignments
    path "${id}.alignment.json", emit: provenance
    path "${id}.markdup.txt", emit: metrics
    script:
    """pan4ngs-discovery bam --config '${cfg}' --id '${id}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${gam}' '${gbz}'"""
    stub:
    """touch ${id}.germline.bam ${id}.germline.bam.bai ${id}.alignment.json ${id}.markdup.txt"""
}

process GERMLINE_CALL {
    tag "$id:$branch"
    publishDir "${params.outdir}/germline/${branch}", mode:'copy'
    input:
    tuple val(id), val(input_sex), val(branch), path(bam), path(bai)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(id), val(branch), path("${id}.${branch}")
    script:
    """pan4ngs-discovery '${branch}' --config '${cfg}' --id '${id}' --sex '${input_sex}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${bam}' '${bai}'"""
    stub:
    """mkdir ${id}.${branch}; touch ${id}.${branch}/stub.txt"""
}

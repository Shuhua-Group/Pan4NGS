process SOMATIC_LEFT {
    tag "$tumor:$chr"
    publishDir "${params.outdir}/somatic/preparation/160.left_align", mode:'copy'
    input:
    tuple val(tumor), val(chr), path(bam), path(bai)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(tumor), val(chr), path("${tumor}.${chr}.left")
    script:
    """pan4ngs-somatic-small left --config '${cfg}' --id '${tumor}' --chr '${chr}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${bam}' '${bai}'"""
    stub:
    """mkdir ${tumor}.${chr}.left; echo '{"chromosome":"${chr}","status":"ready"}' > ${tumor}.${chr}.left/status.json; touch ${tumor}.${chr}.left/${tumor}.${chr}.left.bam ${tumor}.${chr}.left/${tumor}.${chr}.left.bam.bai"""
}
process SOMATIC_MARKDUP {
    tag "$tumor:$chr"
    publishDir "${params.outdir}/somatic/preparation/161.markdup", mode:'copy', pattern:'*.{bam,bai,txt,json}'
    input:
    tuple val(tumor), val(chr), path(left)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(tumor), val(chr), path("${tumor}.${chr}.dedup.bam"), path("${tumor}.${chr}.dedup.bam.bai"), emit: alignments
    path "${tumor}.${chr}.markdup.json", emit: provenance
    path "${tumor}.${chr}.markdup.txt", emit: metrics
    script:
    """pan4ngs-somatic-small markdup --config '${cfg}' --id '${tumor}' --chr '${chr}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${left}'"""
    stub:
    """touch ${tumor}.${chr}.dedup.bam ${tumor}.${chr}.dedup.bam.bai ${tumor}.${chr}.markdup.json ${tumor}.${chr}.markdup.txt"""
}
process MUTECT2_CHR {
    tag "$id:$chr"
    publishDir "${params.outdir}/somatic/snv_indel/chromosomes", mode:'copy'
    input:
    tuple val(id), val(tumor), val(chr), path(bam), path(bai)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(id), val(chr), path("${id}.${chr}.mutect2")
    script:
    """pan4ngs-somatic mutect2 --config '${cfg}' --id '${id}.${chr}' --tumor '${tumor}' --chr '${chr}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${bam}' '${bai}'"""
    stub:
    """mkdir ${id}.${chr}.mutect2; touch ${id}.${chr}.mutect2/${id}.${chr}.filtered.vcf.gz"""
}
process SOMATIC_GATHER {
    tag "$id"
    publishDir "${params.outdir}/somatic/snv_indel", mode:'copy'
    input:
    tuple val(id), path(calls), path(status_dirs)
    path cfg; path resources, stageAs:'resources??/*'
    output:
    tuple val(id), path("${id}.somatic")
    script:
    def paths=(calls instanceof List ? calls : [calls]) + (status_dirs instanceof List ? status_dirs : [status_dirs])
    def args=paths.collect{"'${it}'"}.join(' ')
    """pan4ngs-somatic-small gather --config '${cfg}' --id '${id}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs ${args}"""
    stub:
    """mkdir ${id}.somatic; touch ${id}.somatic/${id}.somatic.final.vcf.gz ${id}.somatic/${id}.somatic.final.vcf.gz.tbi"""
}

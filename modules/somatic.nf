process SOMATIC_BAM {
    tag "$id"
    publishDir "${params.outdir}/somatic/alignments/${id}", mode:'copy', pattern:'*.{bam,bai,json,txt}'
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(gbz), path(dist), path(mini), path(gam)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.somatic.bam"), path("${id}.somatic.bam.bai")
    script:
    """pan4ngs-somatic bam --config '${cfg}' --id '${id}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs '${gam}' '${gbz}'"""
    stub:
    """touch ${id}.somatic.bam ${id}.somatic.bam.bai"""
}

process MUTECT2 {
    tag "$id"
    publishDir "${params.outdir}/somatic/snv_indel", mode:'copy'
    input:
    tuple val(id), val(tumor), val(normal), path(alignments, stageAs: 'alignments/*')
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.mutect2")
    script:
    def args=alignments.collect{"'${it}'"}.join(' ')
    """pan4ngs-somatic mutect2 --config '${cfg}' --id '${id}' --tumor '${tumor}' --normal '${normal}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs ${args}"""
    stub:
    """mkdir ${id}.mutect2; touch ${id}.mutect2/${id}.filtered.vcf.gz ${id}.mutect2/${id}.filtered.vcf.gz.tbi"""
}

process MANTA {
    tag "$id"
    publishDir "${params.outdir}/somatic/sv", mode:'copy'
    input:
    tuple val(id), val(tumor), val(normal), path(alignments, stageAs: 'alignments/*')
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.manta")
    script:
    def args=alignments.collect{"'${it}'"}.join(' ')
    """pan4ngs-somatic manta --config '${cfg}' --id '${id}' --tumor '${tumor}' --normal '${normal}' --cpus ${task.cpus} --memory-gb ${task.memory.toGiga()} --inputs ${args}"""
    stub:
    def vcf=normal ? 'somaticSV' : 'tumorSV'
    """mkdir -p ${id}.manta/results/variants; touch ${id}.manta/results/variants/${vcf}.vcf.gz ${id}.manta/results/variants/${vcf}.vcf.gz.tbi"""
}

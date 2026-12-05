process PREP {
    tag "$id"
    publishDir { "${params.outdir}/${params.input_type == 'fastq' ? '110.fastq_prep' : '111.cram_prep'}/${id}" }, mode:'symlink'
    input:
    tuple val(id), val(sex), path(reads, stageAs: 'reads/*')
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path("${id}.combined_R1.fastq.gz"), path("${id}.combined_R2.fastq.gz"), path('chunks')
    script:
    def args=(reads instanceof List ? reads : [reads]).collect{"'${it}'"}.join(' ')
    """pan4ngs-stage prep --config '${cfg}' --id '${id}' --cpus ${task.cpus} --input-type '${params.input_type}' --inputs ${args}"""
    stub:
    """mkdir chunks; touch ${id}.combined_R1.fastq.gz ${id}.combined_R2.fastq.gz chunks/r1.part000.fq.gz chunks/r2.part000.fq.gz"""
}

process KMC {
    tag "$id"
    publishDir "${params.outdir}/120.kmc", mode:'copy', pattern:'*.kff'
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path("${id}_kmc.kff")
    script:
    """pan4ngs-stage kmc --memory-gb ${task.memory.toGiga()} --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${r1}' '${r2}'"""
    stub:
    """touch ${id}_kmc.kff"""
}

process HAP {
    tag "$id"
    publishDir "${params.outdir}/130.haplotype", mode:'copy', pattern:"${id}.gbz"
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path(kff)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path("${id}.gbz")
    script:
    """pan4ngs-stage hap --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${kff}' '${params.graph_gbz}' '${params.graph_hapl}'"""
    stub:
    """touch ${id}.gbz"""
}

process INDEX {
    tag "$id"
    publishDir "${params.outdir}/130.haplotype", mode:'copy', pattern:"${id}.{dist,min}"
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path(gbz)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path(gbz), path("${id}.dist"), path("${id}.min")
    script:
    """pan4ngs-stage index --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${gbz}'"""
    stub:
    """touch ${id}.dist ${id}.min"""
}

process MAP {
    tag "$id"
    publishDir "${params.outdir}/140.giraffe", mode:'copy', pattern:'*.gam'
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(chunks), path(gbz), path(dist), path(min)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path(r1), path(r2), path(gbz), path(dist), path(min), path("${id}.gam")
    script:
    """pan4ngs-stage map --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${gbz}' '${dist}' '${min}' '${chunks}'"""
    stub:
    """touch ${id}.gam"""
}

process SURJECT {
    tag "$id"
    publishDir "${params.outdir}/150.surject", mode:'copy', pattern:'*.giraffe.sorted.bam*'
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(gbz), path(dist), path(min), path(gam)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(sex), path("${id}.giraffe.sorted.bam"), path("${id}.giraffe.sorted.bam.bai")
    script:
    """pan4ngs-stage surject --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${gam}' '${gbz}'"""
    stub:
    """touch ${id}.giraffe.sorted.bam ${id}.giraffe.sorted.bam.bai"""
}

process SEX {
    tag "$id"
    publishDir "${params.outdir}/155.sex_detect", mode:'copy', pattern:'*.sex*'
    input:
    tuple val(id), val(input_sex), path(bam), path(bai)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.sex"), path(bam), path(bai), emit: classified
    path "${id}.sex.json", emit: qc
    script:
    """pan4ngs-stage sex --sex '${input_sex}' --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${bam}'"""
    stub:
    """if [[ '${id}' == female* ]]; then echo female; else echo male; fi > ${id}.sex; echo '{}' > ${id}.sex.json"""
}

process SPLIT_LEFT {
    tag "$id:$chr"
    input:
    tuple val(id), val(chr), path(sexfile), path(bam), path(bai)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(chr), path(sexfile), path("${id}.${chr}.giraffe.left_shifted.bam"), path("${id}.${chr}.giraffe.left_shifted.bam.bai")
    script:
    """pan4ngs-stage split_left --config '${cfg}' --id '${id}' --cpus ${task.cpus} --chr '${chr}' --inputs '${bam}'"""
    stub:
    """touch ${id}.${chr}.giraffe.left_shifted.bam ${id}.${chr}.giraffe.left_shifted.bam.bai"""
}

process ABRA2 {
    tag "$id:$chr"
    publishDir "${params.outdir}/170.abra2", mode:'copy', pattern:'*.giraffe.realigned.*'
    input:
    tuple val(id), val(chr), path(sexfile), path(bam), path(bai)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(chr), path(sexfile), path("${id}.${chr}.giraffe.realigned.bam"), path("${id}.${chr}.giraffe.realigned.bai")
    script:
    """pan4ngs-stage abra2 --config '${cfg}' --id '${id}' --cpus ${task.cpus} --chr '${chr}' --inputs '${bam}'"""
    stub:
    """touch ${id}.${chr}.giraffe.realigned.bam ${id}.${chr}.giraffe.realigned.bai"""
}

process DV_AUTO {
    tag "$id:$chr"
    publishDir "${params.outdir}/180.dv_autosomes", mode:'copy', pattern:'*.vcf.gz*'
    input:
    tuple val(id), val(chr), path(sexfile), path(bam), path(bai)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(chr), path(sexfile), path("${id}.${chr}.giraffe_dv.vcf.gz"), path("${id}.${chr}.giraffe_dv.vcf.gz.tbi"), path("${id}.${chr}.giraffe_dv.g.vcf.gz"), path("${id}.${chr}.giraffe_dv.g.vcf.gz.tbi")
    script:
    """pan4ngs-stage dv_auto --config '${cfg}' --id '${id}' --cpus ${task.cpus} --chr '${chr}' --inputs '${bam}' '${bai}' '${sexfile}'"""
    stub:
    """touch ${id}.${chr}.giraffe_dv.vcf.gz ${id}.${chr}.giraffe_dv.vcf.gz.tbi ${id}.${chr}.giraffe_dv.g.vcf.gz ${id}.${chr}.giraffe_dv.g.vcf.gz.tbi"""
}

process DV_SEX {
    tag "$id:$chr"
    publishDir "${params.outdir}/181.dv_sex_chr", mode:'copy', pattern:'*.vcf.gz*'
    input:
    tuple val(id), val(chr), path(sexfile), path(bam), path(bai)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), val(chr), path(sexfile), path("${id}.${chr}.giraffe_dv.vcf.gz"), path("${id}.${chr}.giraffe_dv.vcf.gz.tbi"), path("${id}.${chr}.giraffe_dv.g.vcf.gz"), path("${id}.${chr}.giraffe_dv.g.vcf.gz.tbi")
    script:
    """pan4ngs-stage dv_sex --sex '${input_sex}' --config '${cfg}' --id '${id}' --cpus ${task.cpus} --chr '${chr}' --inputs '${bam}' '${bai}' '${sexfile}'"""
    stub:
    """touch ${id}.${chr}.giraffe_dv.vcf.gz ${id}.${chr}.giraffe_dv.vcf.gz.tbi ${id}.${chr}.giraffe_dv.g.vcf.gz ${id}.${chr}.giraffe_dv.g.vcf.gz.tbi"""
}

process POSTPROCESS {
    tag "$id"
    publishDir "${params.outdir}/182.dv_post_process", mode:'copy', pattern:'*.{vcf.gz,vcf.gz.tbi,json}'
    input:
    tuple val(id), path(sexfile), path(auto_vcfs), path(sex_vcfs), path(auto_indexes), path(sex_indexes)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.WGS.final.vcf.gz"), path("${id}.WGS.final.vcf.gz.tbi"), emit: variants
    path "${id}.completeness.json", emit: completeness
    script:
    def args=([sexfile]+auto_vcfs+sex_vcfs).collect{"'${it}'"}.join(' ')
    """pan4ngs-stage postprocess --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs ${args}"""
    stub:
    """touch ${id}.WGS.final.vcf.gz ${id}.WGS.final.vcf.gz.tbi; echo '{}' > ${id}.completeness.json"""
}

process DECONSTRUCT {
    tag "$id"
    publishDir "${params.outdir}/200.vg_genotype", mode:'copy', pattern:'*.{vcf,vcf.gz,vcf.gz.tbi,json}'
    input:
    tuple val(id), val(sex), path(r1), path(r2), path(gbz)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}.pangenie_input.vcf"), path(r1), path(r2), emit: pangenie
    path "${id}.gbz.vcf.gz", emit: graph_vcf
    path "${id}.gbz.vcf.gz.tbi", emit: graph_vcf_index
    path "${id}.panel.json", emit: panel_qc
    script:
    """pan4ngs-stage deconstruct --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${gbz}'"""
    stub:
    """touch ${id}.pangenie_input.vcf ${id}.gbz.vcf.gz ${id}.gbz.vcf.gz.tbi; echo '{}' > ${id}.panel.json"""
}

process PANGENIE {
    tag "$id"
    publishDir "${params.outdir}/210.pangenie", mode:'copy', pattern:'*_genotyping.vcf'
    input:
    tuple val(id), path(panel), path(r1), path(r2)
    path cfg; path resources, stageAs: 'resources/*'
    output:
    tuple val(id), path("${id}_genotyping.vcf")
    script:
    """pan4ngs-stage pangenie --config '${cfg}' --id '${id}' --cpus ${task.cpus} --inputs '${panel}' '${r1}' '${r2}'"""
    stub:
    """printf '##fileformat=VCFv4.2\n' > ${id}_genotyping.vcf"""
}

nextflow.enable.dsl=2
include { PREP; KMC; HAP; MAP; SURJECT; SEX; SPLIT_LEFT; ABRA2; DV_AUTO; DV_SEX; POSTPROCESS; DECONSTRUCT; PANGENIE } from './modules/stages'

workflow {
    if (!(params.variant_type in ['snv_indel','sv'])) error 'Required: --variant_type snv_indel OR --variant_type sv'
    if (!(params.input_type in ['fastq','bam_cram'])) error 'Required: --input_type fastq OR --input_type bam_cram'
    if (!params.input || !params.resources) error 'Required: --input samples.csv --resources resources.json'
    cfg=file(params.resources,checkIfExists:true)
    def c=new groovy.json.JsonSlurper().parseText(cfg.text)
    ['ref','ref_clean','graph_gbz','graph_hapl','par_bed','path_prefix','chromosomes','autosomes','reads_per_chunk','kmer_length','kmc_ram','expansion_bases','exclude_graph_sample'].each {
        if (!c.containsKey(it)) error "Missing resource setting: $it"
    }
    params.graph_gbz=c.graph_gbz; params.graph_hapl=c.graph_hapl
    def refs=[c.ref,c.ref+'.fai',c.ref.replaceFirst(/\.[^.]+$/,'.dict'),c.ref_clean,c.ref_clean+'.fai',c.graph_gbz,c.graph_hapl,c.par_bed]
    if (c.input_cram_ref) refs += [c.input_cram_ref,c.input_cram_ref+'.fai']
    if (c.images) refs += c.images.values()
    resources=Channel.value(refs.unique().collect{file(it,checkIfExists:true)})
    def seen=new HashSet()
    samples=Channel.fromPath(params.input,checkIfExists:true).splitCsv(header:true).collect().flatMap { rows ->
        if (!rows) error 'Sample sheet is empty'
        rows.collect { row ->
            def id=row.sample
            if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !seen.add(id)) error "Invalid or duplicate sample: $id"
            def sex=row.sex ?: 'auto'
            def reads
            if (params.input_type=='fastq') {
                if (!row.fastq_1 || !row.fastq_2 || row.alignment) error "FASTQ mode requires fastq_1 and fastq_2, with alignment empty: $id"
                def r1s=row.fastq_1.split(';').collect{it.trim()}.findAll{it}
                def r2s=row.fastq_2.split(';').collect{it.trim()}.findAll{it}
                if (r1s.size()!=r2s.size()) error "FASTQ mode requires equal R1/R2 lane counts: $id"
                reads=(r1s+r2s).collect{file(it,checkIfExists:true)}
            } else {
                if (!row.alignment || row.fastq_1 || row.fastq_2) error "BAM/CRAM mode requires alignment, with fastq_1 and fastq_2 empty: $id"
                if (!(row.alignment ==~ /.*\.(bam|cram)/)) error "BAM/CRAM mode requires a .bam or .cram file: $id"
                if (row.alignment.endsWith('.cram') && !c.input_cram_ref) error "CRAM input requires input_cram_ref in resources.json: $id"
                reads=[file(row.alignment,checkIfExists:true)]
            }
            tuple(id,sex,reads)
        }
    }
    PREP(samples,Channel.value(cfg),resources)
    KMC(PREP.out,Channel.value(cfg),resources)
    HAP(KMC.out,Channel.value(cfg),resources)
    MAP(HAP.out,Channel.value(cfg),resources)

    if (params.variant_type=='sv') {
        DECONSTRUCT(MAP.out,Channel.value(cfg),resources)
        PANGENIE(DECONSTRUCT.out.pangenie,Channel.value(cfg),resources)
    } else {
        SURJECT(MAP.out,Channel.value(cfg),resources)
        SEX(SURJECT.out,Channel.value(cfg),resources)
        split_tasks=SEX.out.flatMap { id,sexfile,bam,bai -> c.chromosomes.collect{chr -> tuple(id,chr,sexfile,bam,bai)} }
        SPLIT_LEFT(split_tasks,Channel.value(cfg),resources)
        ABRA2(SPLIT_LEFT.out,Channel.value(cfg),resources)
        auto_tasks=ABRA2.out.filter{id,chr,sexfile,bam,bai -> chr in (c.autosomes+['chrM'])}
        sex_tasks=ABRA2.out.filter{id,chr,sexfile,bam,bai ->
            def sex=sexfile.text.trim()
            chr=='chrX' || (chr=='chrY' && sex=='male')
        }
        DV_AUTO(auto_tasks,Channel.value(cfg),resources)
        DV_SEX(sex_tasks,Channel.value(cfg),resources)
        auto_vcfs=DV_AUTO.out.map{id,chr,sexfile,vcf,tbi,gvcf,gtbi -> tuple(id,vcf,tbi)}.groupTuple()
        sex_vcfs=DV_SEX.out.map{id,chr,sexfile,vcf,tbi,gvcf,gtbi -> tuple(id,vcf,tbi)}.groupTuple()
        sex_files=SEX.out.map{id,sexfile,bam,bai -> tuple(id,sexfile)}
        post_inputs=auto_vcfs.join(sex_vcfs).join(sex_files).map{id,autos,auto_indexes,sexes,sex_indexes,sexfile -> tuple(id,sexfile,autos,sexes,auto_indexes,sex_indexes)}
        POSTPROCESS(post_inputs,Channel.value(cfg),resources)
    }
}

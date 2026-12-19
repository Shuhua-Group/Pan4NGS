nextflow.enable.dsl=2
include { PREP; KMC; HAP; INDEX; MAP; SURJECT; SEX; SPLIT_LEFT; ABRA2; DV_AUTO; DV_SEX; POSTPROCESS; DECONSTRUCT; PANGENIE } from './modules/stages'
include { EVIDENCE_BAM; GERMLINE_CALL } from './modules/discovery'
include { SOMATIC } from './workflows/somatic'

workflow {
    def allowed = ['analysis_type','variant_type','input_type','input','resources','pairs','outdir','process_cpus','process_memory']
    def unexpected = params.keySet().findAll { !(it in allowed) }
    if (unexpected) error "Unknown Pan4NGS parameter(s): ${unexpected.join(', ')}. Use underscores in Nextflow options, e.g. --analysis_type somatic. Supported options: ${allowed.join(', ')}"
    if (params.pairs && params.analysis_type!='somatic') error '--pairs requires --analysis_type somatic. Germline runs use --input alone.'
    if (!(params.process_cpus instanceof Integer) || params.process_cpus<1) error '--process_cpus must be a positive integer'
    if (!(params.analysis_type in ['germline','somatic'])) error 'Use --analysis_type germline OR somatic'
    if (params.analysis_type=='somatic' && !params.pairs) error 'Somatic analysis requires --pairs pairs.csv with normal empty (tumor-only)'
    if (!(params.variant_type in ['snv_indel','sv','sv_calling','cnv','str','discovery'])) error 'Required: --variant_type snv_indel, sv, sv_calling, cnv, str or discovery'
    if (params.analysis_type=='somatic' && !(params.variant_type in ['snv_indel','sv'])) error 'Somatic supports snv_indel or sv only'
    def discovery=params.analysis_type=='germline' && params.variant_type in ['sv_calling','cnv','str','discovery']
    if (!(params.input_type in ['fastq','bam_cram'])) error 'Required: --input_type fastq OR --input_type bam_cram'
    if (!params.input || !params.resources) error 'Required: --input samples.csv --resources resources.json'
    cfg=file(params.resources,checkIfExists:true)
    def c=new groovy.json.JsonSlurper().parseText(cfg.text)
    def required=['ref','graph_gbz','path_prefix','chromosomes','reads_per_chunk']
    required += ['graph_hapl','kmer_length','kmc_ram','exclude_graph_sample']
    if (params.analysis_type=='germline' && params.variant_type=='snv_indel') required += ['ref_clean','par_bed','autosomes','expansion_bases']
    required.each { if (!c.containsKey(it)) error "Missing resource setting: $it" }
    ['reads_per_chunk','kmer_length','kmc_ram'].each { if (!(c[it] instanceof Integer) || c[it]<=0) error "Resource setting must be a positive integer: $it" }
    if (!(c.chromosomes instanceof List) || !c.chromosomes || c.chromosomes.unique(false).size()!=c.chromosomes.size() || c.chromosomes.any{!(it instanceof String) || !(it ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)} ) error 'chromosomes must be a nonempty unique list of contig names'
    if (params.analysis_type=='germline' && params.variant_type=='snv_indel') {
        if (!(c.autosomes instanceof List) || c.autosomes.intersect(['chrX','chrY','chrM']) || (c.chromosomes - c.autosomes - ['chrX','chrY','chrM'])) error 'Every configured non-sex chromosome except chrM must be listed in autosomes. Exclude chrX, chrY and chrM from autosomes.'
        if (!(c.expansion_bases instanceof Integer) || c.expansion_bases<0) error 'expansion_bases must be a nonnegative integer'
    }
    if (params.analysis_type=='germline' && params.variant_type=='snv_indel' && (!('chrX' in c.chromosomes) || !c.chromosomes.any{it in (c.autosomes+['chrM'])})) error 'SNV/Indel requires chrX and at least one configured autosome/chrM'
    def refs=[c.ref,c.ref+'.fai',c.graph_gbz]
    refs += c.graph_hapl
    if (params.analysis_type=='germline' && params.variant_type=='snv_indel') refs += [c.ref.replaceFirst(/(\.[^\/.]+)?$/,'.dict'),c.ref_clean,c.ref_clean+'.fai',c.par_bed]
    if (params.analysis_type=='germline' && params.variant_type=='snv_indel') {
        if ((c.gatk3_jar || c.gatk3_java) && c.images?.gatk3) error 'Choose either images.gatk3 or a local GATK3 installation'
        if (c.gatk3_jar) refs += c.gatk3_jar
        if (c.gatk3_java) refs += c.gatk3_java
    }
    if (c.input_cram_ref) refs += [c.input_cram_ref,c.input_cram_ref+'.fai']
    def imageNames=['samtools','pigz','kmc','vg'] + (params.variant_type=='sv' ? ['bcftools','pangenie'] : ['freebayes','gatk3','bedtools','abra2','deepvariant','bcftools'])
    if (params.analysis_type=='somatic') {
        if (!c.somatic_ref || c.somatic_reference_build!='CHM13v2.0') error 'Somatic resources require somatic_ref and somatic_reference_build: CHM13v2.0'
        refs += [c.somatic_ref,c.somatic_ref+'.fai']
        if (params.variant_type=='snv_indel') {
            refs += c.somatic_ref.replaceFirst(/(\.[^\/.]+)?$/,'.dict')
            ['somatic_germline_resource','somatic_pon','somatic_contamination_sites'].each { key ->
                if (c[key]) refs += [c[key],c[key]+'.tbi']
            }
        }
        imageNames=['samtools','pigz','kmc','vg'] + (params.variant_type=='sv' ? ['manta'] : ['gatk4','freebayes','bcftools'])
    }
    if (discovery) {
        if (!c.germline_ref || c.germline_reference_build!='CHM13v2.0') error 'Discovery requires germline_ref and germline_reference_build: CHM13v2.0'
        refs += [c.germline_ref,c.germline_ref+'.fai']
        imageNames=['samtools','pigz','kmc','vg']
        if (params.variant_type in ['sv_calling','discovery']) imageNames += 'manta'
        if (params.variant_type in ['cnv','discovery']) {
            if (!(c.cnv_bin_size instanceof Integer) || c.cnv_bin_size<=0) error 'cnv_bin_size must be a positive integer'
            if (!(c.cnv_chromosomes instanceof List) || !c.cnv_chromosomes || c.cnv_chromosomes.unique(false).size()!=c.cnv_chromosomes.size() || c.cnv_chromosomes.any{!(it in c.chromosomes) || !(it ==~ /chr([1-9]|1[0-9]|2[0-2])/)} ) error 'cnv_chromosomes must be a unique nonempty subset of projected autosomes'
            imageNames += 'cnvnator'
        }
        if (params.variant_type in ['str','discovery']) {
            if (!c.str_catalog || !c.str_catalog_metadata) error 'STR requires a CHM13 str_catalog and str_catalog_metadata'
            refs += [c.str_catalog,c.str_catalog_metadata]; imageNames += 'expansionhunter'
        }
    }
    if (c.images) refs += imageNames.findAll{c.images[it]}.collect{c.images[it]}
    resources=Channel.value(refs.unique().collect{file(it,checkIfExists:true)})
    def seen=new HashSet()
    samples=Channel.fromPath(params.input,checkIfExists:true).splitCsv().toList().flatMap { rows ->
        if (rows.size()<2) error 'Sample sheet is empty'
        def header=rows[0] as List
        if (header.sort(false)!=['alignment','fastq_1','fastq_2','sample','sex']) error 'Expected sample sheet columns: sample,sex,fastq_1,fastq_2,alignment'
        rows.tail().collect { fields ->
            if (fields.size()!=header.size()) error 'Expected five fields in every sample row, including empty fields'
            def row=[header,fields as List].transpose().collectEntries()
            def id=row.sample
            if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !seen.add(id)) error "Invalid or duplicate sample: $id"
            def sex=row.sex ?: 'auto'
            if (!(sex in ['auto','male','female'])) error "Invalid sex for $id: use auto, male or female"
            def reads
            if (params.input_type=='fastq') {
                if (!row.fastq_1 || !row.fastq_2 || row.alignment) error "FASTQ mode requires fastq_1 and fastq_2, with alignment empty: $id"
                def r1s=row.fastq_1.split(';',-1).collect{it.trim()}
                def r2s=row.fastq_2.split(';',-1).collect{it.trim()}
                if ((r1s+r2s).any{ !it }) error "Empty FASTQ lane for $id"
                if (r1s.size()!=r2s.size()) error "FASTQ mode requires equal R1/R2 lane counts: $id"
                if ((r1s+r2s).toSet().size()!=r1s.size()+r2s.size()) error "Repeated FASTQ input for $id"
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
    if (params.analysis_type=='somatic') {
        SOMATIC(samples,Channel.value(cfg),resources,c.chromosomes)
    } else {
    PREP(samples,Channel.value(cfg),resources)
    KMC(PREP.out,Channel.value(cfg),resources)
    HAP(KMC.out,Channel.value(cfg),resources)

    if (discovery) {
        INDEX(HAP.out,Channel.value(cfg),resources)
        MAP(INDEX.out,Channel.value(cfg),resources)
        EVIDENCE_BAM(MAP.out,Channel.value(cfg),resources)
        def branches=params.variant_type=='discovery' ? ['sv_calling','cnv','str'] : [params.variant_type]
        tasks=EVIDENCE_BAM.out.alignments.flatMap { id,sex,bam,bai -> branches.collect{ branch -> tuple(id,sex,branch,bam,bai) } }
        GERMLINE_CALL(tasks,Channel.value(cfg),resources)
    } else if (params.variant_type=='sv') {
        deconstruct_inputs=HAP.out.map { id,sex,r1,r2,chunks,gbz -> tuple(id,sex,r1,r2,gbz) }
        DECONSTRUCT(deconstruct_inputs,Channel.value(cfg),resources)
        PANGENIE(DECONSTRUCT.out.pangenie,Channel.value(cfg),resources)
    } else {
        INDEX(HAP.out,Channel.value(cfg),resources)
        MAP(INDEX.out,Channel.value(cfg),resources)
        SURJECT(MAP.out,Channel.value(cfg),resources)
        SEX(SURJECT.out,Channel.value(cfg),resources)
        split_tasks=SEX.out.classified.flatMap { id,sexfile,bam,bai -> c.chromosomes.findAll{chr -> chr != 'chrY' || sexfile.text.trim()=='male'}.collect{chr -> tuple(id,chr,sexfile,bam,bai)} }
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
        sex_files=SEX.out.classified.map{id,sexfile,bam,bai -> tuple(id,sexfile)}
        post_inputs=auto_vcfs.join(sex_vcfs).join(sex_files).map{id,autos,auto_indexes,sexes,sex_indexes,sexfile -> tuple(id,sexfile,autos,sexes,auto_indexes,sex_indexes)}
        POSTPROCESS(post_inputs,Channel.value(cfg),resources)
    }
    }
}

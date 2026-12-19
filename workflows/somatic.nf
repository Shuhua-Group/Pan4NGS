include { PREP; KMC; HAP; INDEX; MAP; SURJECT } from '../modules/stages'
include { SOMATIC_BAM; MANTA } from '../modules/somatic'

include { SOMATIC_LEFT; SOMATIC_MARKDUP; MUTECT2_CHR; SOMATIC_GATHER } from '../modules/somatic_small'

workflow SOMATIC {
    take:
    samples
    cfg
    resources
    chromosomes
    main:
    // Validate tumor-only case assignments before launching preparation tasks.
    pairs=Channel.fromPath(params.pairs,checkIfExists:true).splitCsv().toList().map { rows ->
        if (rows.size()<2) error 'Pair sheet is empty'
        def header=rows[0] as List
        if (header.sort(false)!=['normal','pair','tumor']) error 'Expected case sheet columns: pair,tumor,normal'
        rows.tail().collect { fields ->
            if (fields.size()!=3) error 'Expected three fields per case with an empty normal field'
            [header,fields as List].transpose().collectEntries()
        }
    }
    validated=samples.collect(flat:false).map{[it]}.combine(pairs.map{[it]}).map { rows, cases ->
        if (!cases) error 'Pair sheet is empty'
        def ids=rows.collect{it[0]}.toSet()
        def used=[] as Set; def caseIds=[] as Set
        def records=cases.collect { row ->
            def id=row.pair?.trim(); def tumor=row.tumor?.trim(); def normal=row.normal?.trim() ?: ''
            if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !caseIds.add(id)) error "Invalid or duplicate pair: $id"
            if (!tumor || !ids.contains(tumor) || (normal && !ids.contains(normal))) error "Unknown or missing sample in pair $id"
            if (normal) error 'Current somatic workflow is tumor-only: leave normal empty'
            if (!used.add(tumor)) error "Sample used in multiple roles or pairs: $tumor"
            tuple(id,tumor,normal)
        }
        if (used!=ids) error 'Every input sample must occur in exactly one pair-sheet role'
        tuple(rows,records)
    }
    all_samples=validated.flatMap{rows,cases -> rows}
    cases=validated.flatMap{rows,cases -> cases}
    PREP(all_samples,cfg,resources)
    KMC(PREP.out,cfg,resources)
    HAP(KMC.out,cfg,resources)
    INDEX(HAP.out,cfg,resources)
    MAP(INDEX.out,cfg,resources)
    if (params.variant_type=='snv_indel') {
        SURJECT(MAP.out,cfg,resources)
        per_chr=SURJECT.out.flatMap{id,sex,bam,bai -> chromosomes.collect{chr -> tuple(id,chr,bam,bai)}}
        SOMATIC_LEFT(per_chr,cfg,resources)
        prepared=SOMATIC_LEFT.out.groupTuple().map { tumor,chrs,dirs ->
            def ready=dirs.findAll{new groovy.json.JsonSlurper().parseText(it.resolve('status.json').text).status=='ready'}
            if (!ready) error "No chromosomes with mapped reads for tumor $tumor"
            tuple(tumor,chrs,dirs)
        }
        ready=prepared.flatMap{tumor,chrs,dirs -> dirs.findAll{new groovy.json.JsonSlurper().parseText(it.resolve('status.json').text).status=='ready'}.collect{dir ->
            def chr=new groovy.json.JsonSlurper().parseText(dir.resolve('status.json').text).chromosome
            tuple(tumor,chr,dir)
        }}
        SOMATIC_MARKDUP(ready,cfg,resources)
        calling=SOMATIC_MARKDUP.out.alignments.combine(cases.map{id,tumor,normal -> tuple(tumor,id)},by:0)
            .map{tumor,chr,bam,bai,id -> tuple(id,tumor,chr,bam,bai)}
        MUTECT2_CHR(calling,cfg,resources)
        case_status=prepared.join(cases.map{id,tumor,normal -> tuple(tumor,id)},by:0).map{tumor,chrs,dirs,id -> tuple(id,dirs)}
        gathered=MUTECT2_CHR.out.map{id,chr,dir -> tuple(id,dir)}.groupTuple().join(case_status)
        SOMATIC_GATHER(gathered,cfg,resources)
    } else {
        SOMATIC_BAM(MAP.out,cfg,resources)
        calling=cases.map{id,tumor,normal -> tuple(tumor,id)}.join(SOMATIC_BAM.out.alignments)
            .map{tumor,id,bam,bai -> tuple(id,tumor,'',[bam,bai])}
        MANTA(calling,cfg,resources)
    }
}

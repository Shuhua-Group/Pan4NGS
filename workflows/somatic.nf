include { PREP; INDEX; MAP } from '../modules/stages'
include { SOMATIC_BAM; MUTECT2; MANTA } from '../modules/somatic'

workflow SOMATIC {
    take:
    samples
    cfg
    resources
    graph_gbz
    main:
    // Validate tumor-only case assignments before launching preparation tasks.
    pairs=Channel.fromPath(params.pairs,checkIfExists:true).splitCsv(header:true).collect()
    validated=samples.collect(flat:false).map{[it]}.combine(pairs.map{[it]}).map { rows, cases ->
        if (!cases) error 'Pair sheet is empty'
        def ids=rows.collect{it[0]}.toSet()
        def used=[] as Set; def caseIds=[] as Set
        def records=cases.collect { row ->
            def id=row.pair?.trim(); def tumor=row.tumor?.trim(); def normal=row.normal?.trim() ?: ''
            if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !caseIds.add(id)) error "Invalid or duplicate pair: $id"
            if (!tumor || !ids.contains(tumor) || (normal && !ids.contains(normal))) error "Unknown or missing sample in pair $id"
            if (normal) error 'Current somatic workflow is tumor-only: leave normal empty'
            if (tumor==normal) error "Tumor and normal must differ: $id"
            [tumor,normal].findAll{it}.each { sample ->
                if (!used.add(sample)) error "Sample used in multiple roles or pairs: $sample; use separate runs for shared normals"
            }
            tuple(id,tumor,normal)
        }
        if (used!=ids) error 'Every input sample must occur in exactly one pair-sheet role'
        tuple(rows,records)
    }
    all_samples=validated.flatMap{rows,cases -> rows}
    cases=validated.flatMap{rows,cases -> cases}
    PREP(all_samples,cfg,resources)
    full_graph_reads=PREP.out.combine(graph_gbz).map { id,sex,r1,r2,chunks,graph ->
        tuple(id,sex,r1,r2,chunks,graph)
    }
    INDEX(full_graph_reads,cfg,resources)
    MAP(INDEX.out,cfg,resources)
    SOMATIC_BAM(MAP.out,cfg,resources)
    calling=cases.map{id,tumor,normal -> tuple(tumor,id)}.join(SOMATIC_BAM.out)
        .map{tumor,id,bam,bai -> tuple(id,tumor,'',[bam,bai])}
    if (params.variant_type=='snv_indel') MUTECT2(calling,cfg,resources)
    else MANTA(calling,cfg,resources)
}

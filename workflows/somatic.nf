include { PREP; KMC; HAP; INDEX; MAP } from '../modules/stages'
include { SOMATIC_BAM; MUTECT2; MANTA } from '../modules/somatic'

workflow SOMATIC {
    take:
    samples
    cfg
    resources
    graph_gbz
    main:
    // Resolve every pair before launching any preparation task. A sample belongs
    // to one case per run, preventing ambiguous graph assignment and output reuse.
    pairs=Channel.fromPath(params.pairs,checkIfExists:true).splitCsv(header:true).collect()
    validated=samples.collect(flat:false).map{[it]}.combine(pairs.map{[it]}).map { rows, cases ->
        if (!cases) error 'Pair sheet is empty'
        def ids=rows.collect{it[0]}.toSet()
        def used=[] as Set; def caseIds=[] as Set
        def records=cases.collect { row ->
            def id=row.pair?.trim(); def tumor=row.tumor?.trim(); def normal=row.normal?.trim() ?: ''
            if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !caseIds.add(id)) error "Invalid or duplicate pair: $id"
            if (!tumor || !ids.contains(tumor) || (normal && !ids.contains(normal))) error "Unknown or missing sample in pair $id"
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
    normals=cases.filter{id,tumor,normal -> normal}.map{id,tumor,normal -> tuple(normal,id)}
    normal_reads=PREP.out.join(normals).map{id,sex,r1,r2,chunks,pair -> tuple(id,sex,r1,r2,chunks)}
    KMC(normal_reads,cfg,resources)
    HAP(KMC.out,cfg,resources)
    tumor_only=cases.filter{id,tumor,normal -> !normal}.map{id,tumor,normal -> tuple(tumor,id)}
    full_graph_reads=PREP.out.join(tumor_only).combine(graph_gbz).map { id,sex,r1,r2,chunks,pair,graph ->
        tuple(id,sex,r1,r2,chunks,graph)
    }
    INDEX(HAP.out.mix(full_graph_reads),cfg,resources)
    graph_by_normal=INDEX.out.map{id,sex,r1,r2,chunks,gbz,dist,mini -> tuple(id,gbz,dist,mini)}
    paired_tumors=cases.filter{id,tumor,normal -> normal}.map{id,tumor,normal -> tuple(tumor,normal)}
    paired_tumor_reads=PREP.out.join(paired_tumors).map { tumor,sex,r1,r2,chunks,normal -> tuple(normal,tumor,sex,r1,r2,chunks) }
    tumor_map=paired_tumor_reads.join(graph_by_normal).map { normal,tumor,sex,r1,r2,chunks,gbz,dist,mini -> tuple(tumor,sex,r1,r2,chunks,gbz,dist,mini) }
    MAP(INDEX.out.mix(tumor_map),cfg,resources)
    SOMATIC_BAM(MAP.out,cfg,resources)
    tumor_bams=cases.map{id,tumor,normal -> tuple(tumor,id,normal)}.join(SOMATIC_BAM.out)
    paired= tumor_bams.filter{tumor,id,normal,bam,bai -> normal}
        .map{tumor,id,normal,bam,bai -> tuple(normal,id,tumor,bam,bai)}
        .join(SOMATIC_BAM.out)
        .map{normal,id,tumor,tbam,tbai,nbam,nbai -> tuple(id,tumor,normal,[tbam,tbai,nbam,nbai])}
    unpaired=tumor_bams.filter{tumor,id,normal,bam,bai -> !normal}
        .map{tumor,id,normal,bam,bai -> tuple(id,tumor,'',[bam,bai])}
    calling=paired.mix(unpaired)
    if (params.variant_type=='snv_indel') MUTECT2(calling,cfg,resources)
    else MANTA(calling,cfg,resources)
}

# Changelog

## 0.3.0 — updates on the main branch

### Source snapshots

- The [Zenodo archive](https://doi.org/10.5281/zenodo.25198909) contains commit [`9d2448e`](https://github.com/Shuhua-Group/Pan4NGS/tree/9d2448e3cf41ffbe021bf860ca0462ce5ad0e741), including the germline discovery and somatic workflows.
- The [GitHub release](https://github.com/Shuhua-Group/Pan4NGS/releases/tag/v0.3.0) has automatically generated source archives from the earlier tag `v0.3.0` at commit [`9f9a902`](https://github.com/Shuhua-Group/Pan4NGS/tree/9f9a90210ad440460f30beec3ac33ad200fad5b2). These include the DeepVariant and PanGenie workflows only.

Both snapshots use version 0.3.0. Record the exact commit for each run.

The latest entries and user guides describe the current workflow. Earlier entries document superseded implementations.

### Launch parameters and resource handling

- Reject unknown workflow options and require `--analysis_type somatic` when a case sheet is supplied.
- Keep resources with the same filename in separate staging directories.
- Support a local GATK3 JAR and Java executable as an alternative to the GATK3 image. Include these files in resource checks.
- Document the launch parameters, per-branch results and workflow checks.

### Input validation and caller checks

- Reject empty or malformed input sheets and repeated FASTQ paths within a sample. Stage lanes separately so that files with identical names retain their order.
- Preserve read names, read groups and non-coordinate fields during contig renaming. Use the sample ID for the read group and remove the fixed platform label.
- Check chromosome and panel consistency, enforce resource bounds and protect existing resource locks during verification.
- Check each tumor VCF against its expected case and sample before gathering. Restrict contamination pileups and filtering to the chromosome being analyzed. Publish duplicate metrics and provenance.
- Add Nextflow command tests and document the scope of personalized graph analysis, tumor-only results and resource verification.

### Workflow and documentation synchronization

- Redraw the overview with shared preparation above three green/blue/purple analysis towers; separate PanGenie graph input from alignment-based callers and show somatic small-variant/SV routes in parallel.
- Synchronize the homepage and user guides with all current analysis choices, resource templates, run commands and native output paths. Remove internal step codes from the somatic quick start.
- Clarify that Giraffe is used by every alignment-based route, while PanGenie consumes the personal graph and paired reads directly. No pipeline logic or version change.

### Personal-graph and source-route correction, 19 December 2026

- Supersede the earlier full-graph tumor-only implementation: restore per-sample KMC/KFF, CPC2 haplotype sampling and Giraffe, following the project owner's supplied array workflow.
- Share the existing germline SURJECT process for somatic SNV/Indel; restore steps 160 (per-chromosome left alignment), 161 (GATK MarkDuplicates) and 190 (per-chromosome tumor-only Mutect2; no ABRA2 input).
- Retain both native filtered and final selected VCFs, with explicit chromosome completion/zero-read accounting; protect all chromosome-to-case assignments.
- Keep Manta on an SV-aware projection/evidence path from the same personal graph; no left alignment or ABRA2 there.
- Reorder towers: SV green, germline SNV/Indel blue, somatic purple; retain common graph/mapping stages. The Git tag `v0.3.0` remains at `9f9a902`.

### Germline discovery and tumor-only scope, 19 December 2026 (graph policy superseded)

- Restrict the current somatic entry point to tumor-only; use the full CPC2 graph, reject normal assignments before work, and remove KMC/haplotype resource requirements. Earlier paired prototypes are superseded.
- Add optional germline `sv_calling` (Manta), `cnv` (CNVnator), `str` (ExpansionHunter) and combined `discovery` branches.
- Prepare separate evidence BAMs with supplementary alignments and duplicate marking; retain the existing germline DeepVariant and PanGenie paths.
- Require explicit autosomal CNV bins/contigs and a CHM13 repeat catalog with reference/catalog identity metadata. Preserve separate native outputs and per-caller provenance.
- Update the workflow overview, branch guides, resource preflight and engineering tests. These engineering checks do not establish biological accuracy.

### Somatic development extension, 18 December 2026 (graph and paired-mode policy superseded)

- Add opt-in `--analysis_type somatic`, `--pairs`, Mutect2 SNV/Indel and Manta SV workflows for matched and tumor-only samples.
- Use a normal-derived shared graph for matched pairs and the full configured graph for tumor-only samples.
- Add isolated somatic BAM preparation, native caller outputs, resource checks and English quick-start documentation. Preserve existing germline step semantics and chunking.
- Repair the shared FASTQ chunk CPU variable and resolve HAP graph paths directly from the configuration instead of module-scoped runtime parameter mutation.
- Engineering tests passed; real somatic accuracy and runtime validation remain outstanding. This development snapshot has no new archive DOI.


## 0.3.0 — 7 December 2026 correction

- Remove the undefined `input_sex` argument from `DV_SEX`; use the upstream
  sex file for sex-chromosome calling. Add a non-stub Nextflow command test.
  The software version remains 0.3.0.

## 0.3.0 — private development corrections, 6 December 2026

The software version remains 0.3.0 at the project owner's request. Identify each
snapshot by its Git commit; earlier 0.3.0 archives remain preserved and are not
interchangeable with this corrected snapshot. Existing benchmark results are
not relabelled as validation of these changes.

- Preserve DeepVariant GT, likelihoods and PAR treatment during final concatenation;
  remove whole-chromosome strict-haploid filtering and regex genotype rewriting.
- Require the complete expected chromosome set and fail on zero-read expected
  chromosomes, duplicate inputs, empty VCFs or unresolved sex routing.
- Honour explicit sample-sheet sex, and write sex-routing and completeness JSON.
- Separate graph sampling from mapping-index construction. PanGenie now consumes
  the personalized graph directly; the SV branch does not run Giraffe.
- Use allocated thread counts for PanGenie; bound GAM copy memory and check KMC
  RAM against allocated memory. Limit resource checks to the selected branch.
- Add semantic VCF regression tests, Nextflow stub integration CI, resource
  preflight/lock tooling, MIT licensing and software citation metadata.
- CPC2 graph download entry: https://pog.fudan.edu.cn/cpc/#/phaseii. Approved
  resource/container identities, a real whole-genome benchmark and a production
  compatibility matrix remain to be recorded.

Pre-correction local snapshot: `a3cbd0b83f691ebdc80c9705cb3d0ed6fedf4157`.
Pre-correction remote snapshot: `1b7eb3d24358a909b0d295e16ea17ad8ec8a7714`.

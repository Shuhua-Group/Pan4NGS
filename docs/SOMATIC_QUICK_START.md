# Pan4NGS tumor-only quick start

**Version:** 0.4.0-dev (development snapshot, 19 December 2026)
**Input:** paired-end short-read WGS, supplied as FASTQ or BAM/CRAM read sources
**Coordinates:** CHM13v2.0

The current somatic workflow supports **tumor-only** SNV/Indel analysis with Mutect2 and SV candidate discovery with Manta. Each sample uses **KMC → KFF → vg haplotypes diploid sampling → personal GBZ → Giraffe mapping**. Tumor-only specifies the caller design; it does not bypass personal-graph construction. Matched tumor–normal case assignments are rejected before preparation.

This extension has engineering tests, including actual HTSlib BAM operations. Real vg/GATK/Manta end-to-end runs and biological tumor-only benchmarking remain outstanding. The archived 0.3.0 germline DOI does not validate this extension.

## 1. Prepare tools and resources

Use Linux, Nextflow ≥24.10, Java ≥17, Python ≥3.9, Bash, gzip, GNU `split` and `pigz`. The `local` and `slurm` profiles are supported.

```bash
chmod +x bin/pan4ngs-*
cp examples/resources.somatic.json resources.json
```

Replace every `/absolute/...` placeholder. Set `runtime` and `bind` for your Singularity/Apptainer installation. Supply local SIF images in `images`, or omit an image entry if that tool is available on compute-node PATH.

| Tool | Required interface |
|---|---|
| KMC | `kmc` with KFF output |
| vg | `haplotypes`, `index`, `minimizer`, `giraffe`, `surject`; **`--supplementary`** support is required for the SV evidence path |
| samtools | `view`, `sort`, `fixmate -m`, `markdup`, `index`, `quickcheck` |
| FreeBayes / bcftools | `bamleftalign` for chromosome-level left alignment; bcftools `concat`, `view`, `index` for final callsets |
| GATK 4 | `MarkDuplicates`, `Mutect2`, `LearnReadOrientationModel`, `FilterMutectCalls`; optional `GetPileupSummaries`, `CalculateContamination` |
| Manta | `configManta.py` and its generated `runWorkflow.py`, including the installation's Python runtime |

KMC and a matching CPC2 `.hapl` index are required by both somatic branches. The germline GATK 3 image is not the somatic GATK 4 image. Use `images.gatk4` for SNV/Indel and `images.manta` for SV. Freeze actual tool versions and image digests; production compatibility is not certified. The SV BAM process rejects vg versions lacking supplementary-alignment support.

| Resource | Contract |
|---|---|
| `graph_gbz`, `graph_hapl` | Matching CPC2 CHM13 graph and haplotype index for sample-specific graph construction |
| `kmer_length`, `kmc_ram` | KMC k-mer length (default/example 29) and RAM budget; KMC RAM must be ≤80% of the task memory |
| `ref` | Existing graph reference file with adjacent `.fai` |
| `somatic_ref` | Exact CHM13 FASTA represented by the projected paths, with `.fai`; Mutect2 also requires a matching `.dict` (`chm13v2.0.dict` for `chm13v2.0.fa`) |
| `somatic_reference_build` | `CHM13v2.0` |
| `path_prefix` | Coordinate-name prefix to remove, usually `CHM13#0#` |
| `chromosomes` | Projected reference paths, all present in `somatic_ref`; include all intended WGS contigs |
| `input_cram_ref` | Original reference used to encode input CRAM, often GRCh38, with `.fai`; separate from `somatic_ref` |
| `reads_per_chunk` | Paired-read chunk size |
| `somatic_germline_resource` | Optional indexed CHM13 population AF VCF for Mutect2 |
| `somatic_pon` | Optional indexed CHM13 panel-of-normals VCF for Mutect2 |
| `somatic_contamination_sites` | Optional indexed CHM13 population SNP VCF for contamination estimation |
| `somatic_af_not_in_resource` | AF for alleles absent from the resource; default `1e-6`, matching the supplied array script |

Set unavailable optional resources to `null`. Optional VCFs require adjacent `.tbi` files and matching contig names/lengths. Do not relabel GRCh38 gnomAD/PoN/contamination sites as CHM13. Graph/reference sequence identity and resource suitability require provenance checks beyond contig lengths. Missing contamination estimates are recorded as absent, never zero.

```bash
bin/pan4ngs-preflight --analysis-type somatic --variant-type snv_indel \
  --resources resources.json --output resources.somatic.lock.json
```

For Manta, use `--variant-type sv` and a different output lock. Run preflight separately before Nextflow. Repeat the command with `--verify-lock` and a new output path to check the hashes against a saved lock.

## 2. List tumor samples

```bash
cp examples/samples.tumor_only.fastq.csv samples.csv
cp examples/pairs.tumor_only.csv pairs.csv
```

`samples.csv`:

```csv
sample,sex,fastq_1,fastq_2,alignment
CASE02_T,auto,/data/CASE02_T.R1.fastq.gz,/data/CASE02_T.R2.fastq.gz,
```

`pairs.csv` retains the existing case-sheet format; **leave `normal` empty**:

```csv
pair,tumor,normal
CASE02,CASE02_T,
```

Each sample must appear in exactly one tumor role, with unique sample/case IDs. Multi-lane FASTQs use equal, ordered semicolon-separated R1/R2 path lists. All lanes are treated as one merged library; library-aware and UMI workflows are not implemented. The `sex` column is retained for sample-sheet compatibility but does not impose germline ploidy on somatic calling.

For BAM/CRAM use `examples/samples.somatic.bam_cram.csv` and `examples/pairs.somatic.csv`, with FASTQ columns empty. Alignments supply reads: paired reads are extracted and remapped to CPC2. Unpaired/singleton reads are discarded; original read-group/library labels are not retained. GRCh38 alignments are not passed directly to CHM13 callers or coordinate-lifted.

## 3. Run a branch

**Tumor-only SNV/Indel — Mutect2**

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type snv_indel \
  --input_type fastq --input samples.csv --pairs pairs.csv \
  --resources resources.json --process_cpus 24 --process_memory '160 GB' \
  --outdir results/tumor_only_snv_indel -work-dir work/tumor_only_snv_indel \
  -profile slurm -resume
```

For **tumor-only SV candidates**, run Manta separately.

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type sv \
  --input_type fastq --input samples.csv --pairs pairs.csv \
  --resources resources.json \
  --outdir results/tumor_only_sv -work-dir work/tumor_only_sv \
  -profile slurm -resume
```

For BAM/CRAM use `--input_type bam_cram`. For one Linux server use `-profile local`. Requests are per task. Retain work storage for `-resume` and the published FASTQ/chunk symlinks.

Mutect2 uses allocated PairHMM threads and a Java heap of 75% of task memory. Manta runs locally inside its assigned Nextflow/Slurm task, without nested scheduler submission. Not every subcommand uses all allocated CPUs.

## 4. Read the outputs

Both tumor-only branches use read k-mers to sample CPC2 haplotypes before Giraffe mapping. For somatic SNV/Indel, **the same SURJECT process used by germline SNV/Indel** produces the coordinate-sorted graph-projected BAM. The following steps prepare and filter the calls.

1. Extract each configured chromosome, normalize coordinate names to CHM13, and left-align with `bamleftalign`.
2. Run **GATK MarkDuplicates**, retaining duplicate-marked reads (`REMOVE_DUPLICATES=false`) and an adjacent BAM index.
3. Run tumor-only Mutect2 **per chromosome**. Learn orientation priors and run FilterMutectCalls for that chromosome. When sites are supplied, estimate contamination separately for each chromosome before filtering. These estimates may be unstable when few informative sites are available. ABRA2 is specific to the germline DeepVariant workflow.
4. Check each chromosome against the case ID, tumor sample and VCF header. Concatenate the filtered VCFs and select records marked `PASS` or `.` (unfiltered) for a second VCF. Preserve the native INFO and FORMAT fields. Both callsets are indexed.

No mapped reads on a chromosome produce an explicit `zero_reads_skipped` status, rather than an invented negative result. All configured chromosomes must have a status; every `ready` chromosome must have a caller output. A sample with no callable chromosomes fails. Read-based skips are not a claim of complete genome coverage.

For **Manta SV**, the same personal graph and Giraffe GAM feed an SV-aware surjection path that retains supplementary/SA and discordant-pair evidence, repairs mates and uses samtools duplicate marking. This path bypasses left alignment/ABRA2. Thus graph sampling and mapping are shared in logic, while projection/preparation settings preserve evidence appropriate to each caller. The germline/somatic SNV SURJECT path retains the existing `--prune-low-cplx` behavior; SV-aware projection enables `--supplementary` instead. The figure shows these as a common projection stage, not as a claim that every caller consumes a byte-identical BAM.

| Branch | Output under `<outdir>` | Meaning |
|---|---|---|
| Mutect2 chromosome calls | `somatic/snv_indel/chromosomes/<case>.<chr>.mutect2/` | Native VCF/stats, learned priors, optional contamination tables and provenance |
| Combined filtered calls | `somatic/snv_indel/<case>.somatic/<case>.somatic.filtered.vcf.gz` and `.tbi` | All native FilterMutectCalls records, including filtered records |
| Final selected calls | `somatic/snv_indel/<case>.somatic/<case>.somatic.final.vcf.gz` and `.tbi` | `PASS`/`.` records selected with bcftools; no multiallelic splitting or genotype rewriting |
| Chromosome ledger | `somatic/snv_indel/<case>.somatic/chromosome_status.json` | Called and zero-read chromosomes |
| Manta | `somatic/sv/<case>.manta/results/variants/tumorSV.vcf.gz` and `.tbi` | Native **unscored tumor-only SV candidates**, not a confirmed somatic callset |

Chromosome left-alignment outputs, duplicate-marked BAMs, GATK metrics and provenance files appear under `somatic/preparation/`; Manta's evidence BAM, index, metrics and provenance are under `somatic/alignments/<sample>/`. Execution reports are in `pipeline_info/`. A case sheet with a matched normal remains unsupported and is rejected before any preparation task.

Without a matched normal and suitable CHM13 population/PoN resources, germline variants and artifacts are harder to distinguish. Sample-derived diploid graph sampling may affect aneuploid or low-VAF tumor alleles; the shared preparation requires independent biological validation. Projection, left alignment and caller-specific evidence effects need independent evaluation. Purity, ploidy, absolute copy number and repeat mosaicism are not inferred.

## 5. Validate before scientific use

Freeze code, image versions and reference/graph checksums. Evaluate tumor-only results against independently established somatic truth, stratified by VAF, variant class and genomic context. A matched normal may inform independent validation without being an input to this workflow. HG002 germline reads alone are not tumor-only validation. Real-caller runtime, CPU hours, peak memory and somatic accuracy estimates are not supplied by the engineering tests.

[Manta guide](https://github.com/Illumina/manta/blob/v1.6.0/docs/userGuide/README.md) · [GATK FilterMutectCalls](https://gatk.broadinstitute.org/hc/en-us/articles/4409917406107-FilterMutectCalls)

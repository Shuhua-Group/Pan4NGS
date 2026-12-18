# Pan4NGS tumor-only quick start

**Version:** 0.4.0-dev (development snapshot, 19 December 2026)
**Input:** paired-end short-read WGS, supplied as FASTQ or BAM/CRAM read sources
**Coordinates:** CHM13v2.0

The current somatic workflow supports **tumor-only** SNV/Indel analysis with Mutect2 and SV candidate discovery with Manta. It uses the **full configured CPC2 graph** and does not perform diploid haplotype sampling from tumor reads. Matched tumor–normal case assignments are rejected before preparation; the earlier paired prototype remains available only in Git history.

This extension has engineering tests, including actual HTSlib BAM operations. Real vg/GATK/Manta end-to-end runs and biological tumor-only benchmarking remain outstanding. The archived 0.3.0 germline DOI does not validate this extension.

## 1. Prepare tools and resources

Use Linux, Nextflow ≥24.10, Java ≥17, Python ≥3.9, Bash, gzip, GNU `split` and `pigz`. The `local` and `slurm` profiles are supported.

```bash
chmod +x bin/pan4ngs-stage bin/pan4ngs-somatic bin/pan4ngs-preflight
cp examples/resources.somatic.json resources.json
```

Replace every `/absolute/...` placeholder. Set `runtime` and `bind` for your Singularity/Apptainer installation. Supply local SIF images in `images`, or omit an image entry if that tool is available on compute-node PATH.

| Tool | Required interface |
|---|---|
| vg | `index`, `minimizer`, `giraffe`, **`surject --supplementary`**; graph-format compatibility required |
| samtools | `view`, `sort`, `fixmate -m`, `markdup`, `index`, `quickcheck` |
| GATK 4 | `Mutect2`, `LearnReadOrientationModel`, `FilterMutectCalls`; optional `GetPileupSummaries`, `CalculateContamination` |
| Manta | `configManta.py` and its generated `runWorkflow.py`, including the installation's Python runtime |

No KMC or haplotype index is required by the tumor-only branch. The germline GATK 3 image is not the somatic GATK 4 image. Use `images.gatk4` for SNV/Indel and `images.manta` for SV. Freeze actual tool versions and image digests; production compatibility is not certified. The BAM process rejects vg versions lacking supplementary-alignment support.

| Resource | Contract |
|---|---|
| `graph_gbz` | Full configured CPC2 CHM13 graph; not a tumor-derived diploid sample |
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

Set unavailable optional resources to `null`. Optional VCFs require adjacent `.tbi` files and matching contig names/lengths. Do not relabel GRCh38 gnomAD/PoN/contamination sites as CHM13. Graph/reference sequence identity and resource suitability require provenance checks beyond contig lengths. Missing contamination estimates are recorded as absent, never zero.

```bash
bin/pan4ngs-preflight --analysis-type somatic --variant-type snv_indel \
  --resources resources.json --output resources.somatic.lock.json
```

Use `--variant-type sv` for the Manta resource lock. File checks do not establish biological accuracy.

## 2. List tumor samples

```bash
cp examples/samples.tumor_only.fastq.csv samples.csv
cp examples/pairs.tumor_only.csv pairs.csv
```

`samples.csv`:

```csv
sample,sex,fastq_1,fastq_2,alignment
CASE02,auto,/data/CASE02.R1.fastq.gz,/data/CASE02.R2.fastq.gz,
```

`pairs.csv` retains the existing case-sheet format; **leave `normal` empty**:

```csv
pair,tumor,normal
CASE02,CASE02,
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

For **tumor-only SV candidates**, change `--variant_type` to `sv` and use distinct output/work directories. For BAM/CRAM use `--input_type bam_cram`. For one Linux server use `-profile local`. Requests are per task. Retain work storage for `-resume` and the published FASTQ/chunk symlinks.

Mutect2 uses allocated PairHMM threads and a Java heap of 75% of task memory. Manta runs locally inside its assigned Nextflow/Slurm task, without nested scheduler submission. Not every subcommand uses all allocated CPUs.

## 4. Read the outputs

The workflow indexes the full CPC2 graph, maps compressed read chunks with Giraffe, surjects with supplementary alignments, normalizes coordinate names/equivalent CIGAR operations, repairs mates, coordinate-sorts and **marks** duplicates. Available supplementary/SA, clipping and discordant-pair evidence is retained. It does not run germline sex routing, left alignment, ABRA2, DeepVariant postprocessing or PanGenie. Alignment BAMs and duplicate metrics are under `somatic/alignments/<sample>/`.

| Branch | Output under `<outdir>` | Meaning |
|---|---|---|
| Mutect2 | `somatic/snv_indel/<case>.mutect2/<case>.filtered.vcf.gz` and `.tbi` | Native FilterMutectCalls records, retaining PASS and filtered entries |
| Manta | `somatic/sv/<case>.manta/results/variants/tumorSV.vcf.gz` and `.tbi` | Native **unscored tumor-only SV candidates**, not a confirmed somatic callset |

Mutect2 retains unfiltered VCF/stats, orientation priors and optional contamination estimates. Without a matched normal and suitable CHM13 population/PoN resources, germline variants and artifacts are harder to distinguish. Manta's other native outputs/statistics are retained. Its tumor-only model does not provide matched-normal somatic scoring or general CNV inference.

Caller directories contain `provenance.json`; execution reports are in `pipeline_info/`. No PASS-only extraction, normalization, multiallelic splitting, BND collapsing or genotype rewriting is added. Graph projection can alter novel-SV and low-VAF evidence; successful execution does not establish accuracy. Purity, ploidy, absolute copy number and repeat mosaicism are not inferred.

## 5. Validate before scientific use

Freeze code, image versions and reference/graph checksums. Evaluate tumor-only results against independently established somatic truth, stratified by VAF, variant class and genomic context. A matched normal may inform independent validation without being an input to this workflow. HG002 germline reads alone are not tumor-only validation. Real-caller runtime, CPU hours, peak memory and somatic accuracy estimates are not supplied by the engineering tests.

[Manta guide](https://github.com/Illumina/manta/blob/v1.6.0/docs/userGuide/README.md) · [GATK FilterMutectCalls](https://gatk.broadinstitute.org/hc/en-us/articles/4409917406107-FilterMutectCalls)

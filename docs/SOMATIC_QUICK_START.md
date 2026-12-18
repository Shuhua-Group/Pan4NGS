# Pan4NGS somatic quick start

**Version:** 0.4.0-dev (development snapshot, 18 December 2026)  
**Author:** HumPOG, Fudan University  
**Input:** paired-end short-read WGS, supplied as FASTQ or BAM/CRAM read sources  
**Coordinates:** CHM13v2.0

This extension supports matched tumor–normal and tumor-only analyses. Existing germline commands remain valid: `--analysis_type` defaults to `germline`. Select the new workflow with `--analysis_type somatic`, and select one caller branch with `--variant_type snv_indel` or `--variant_type sv`.

The development snapshot has engineering tests. It has **not** been validated end to end with real tumor data, production graph resources, GATK and Manta containers, or a somatic truth set. The v0.3.0 software DOI and germline validation do not validate this extension.

## 1. Prepare the software and resources

Unpack the versioned source package and change into its top-level directory. Use Linux, Nextflow ≥24.10, Java ≥17, Python ≥3.9, Bash, gzip, GNU `split` and `pigz`. Both `-profile local` and `-profile slurm` are supported.

```bash
chmod +x bin/pan4ngs-stage bin/pan4ngs-somatic bin/pan4ngs-preflight
cp examples/resources.somatic.json resources.json
```

Edit every `/absolute/...` placeholder in `resources.json` to point to your files. Set `images` entries to local Singularity/Apptainer SIF files, or omit a tool's image entry if its executables are on the compute-node PATH. Set `runtime` and `bind` appropriately. Required executable interfaces are:

| Tool | Required interface |
|---|---|
| vg | Compatible graph/haplotype formats; `haplotypes`, `index`, `minimizer`, `giraffe`; **`surject --supplementary`** |
| KMC | `kmc`, KFF output; used only for matched normals |
| samtools | `view`, `sort`, `fixmate -m`, `markdup`, `index`, `quickcheck` |
| GATK 4 | `Mutect2`, `LearnReadOrientationModel`, `FilterMutectCalls`; optionally `GetPileupSummaries` and `CalculateContamination` |
| Manta | `configManta.py` on PATH and its generated `runWorkflow.py`; supply the Python runtime required by the installation, preferably inside its container |

The GATK 3 image used by germline ABRA2 preparation is **not** the GATK 4 image. Supply `images.gatk4` for somatic SNV/Indel and `images.manta` for SV. No automatic installation or version substitution is performed. Check the actual `vg surject --help` inside your vg image before starting a large run; the somatic BAM process rejects versions without supplementary-alignment support. Production tool versions and image digests still need to be frozen and validated.

| Resource setting | Contract |
|---|---|
| `graph_gbz`, `graph_hapl` | Matching CPC2 graph and haplotype index; retain the existing graph resource setup. The haplotype index is currently required in the configuration even in tumor-only runs, although it is not used for sampling there. |
| `ref` | Existing graph reference path, with `.fai`; retain its original meaning. |
| `somatic_ref` | **Exact CHM13-coordinate FASTA represented by the projected reference paths**, with `.fai` and, for Mutect2, a matching `.dict`. For `chm13v2.0.fa`, the dictionary is `chm13v2.0.dict`. |
| `somatic_reference_build` | Must be `CHM13v2.0`. This declaration and name/length checks do not prove sequence identity; verify the graph/reference provenance. |
| `path_prefix` | Reference-path prefix to remove from SAM coordinate fields, usually `CHM13#0#`. |
| `chromosomes` | Reference paths to project; they must exist in the graph and `somatic_ref`. Include all intended WGS contigs. |
| `input_cram_ref` | For CRAM, the **original alignment reference**, usually GRCh38, plus `.fai`. This is separate from `somatic_ref`. |
| `reads_per_chunk`, `kmer_length`, `kmc_ram` | Existing preparation and normal-graph sampling settings; `kmc_ram` must be ≤80% of the task's requested memory. |
| `somatic_germline_resource` | Optional indexed CHM13 VCF with population allele frequencies suitable for Mutect2. Use `null` if unavailable. |
| `somatic_pon` | Optional indexed CHM13 panel-of-normals VCF suitable for Mutect2. Use `null` if unavailable. |
| `somatic_contamination_sites` | Optional indexed CHM13 population SNP VCF with suitable AF annotations for GATK pileup summaries. Use `null` if unavailable. |

Optional VCFs require adjacent `.tbi` files and matching contig names/lengths. Do not substitute a GRCh38 gnomAD, PoN or contamination VCF, and do not relabel its coordinates. Resource preparation, sequence validation and any independently validated liftover are outside this module. Omitted resources are recorded as absent; missing contamination estimates are **not** converted to zero. Without a matched normal and appropriate population/PoN resources, germline and technical artifacts are harder to distinguish.

Record and check file identities before analysis:

```bash
python3 -m json.tool resources.json > /dev/null
bin/pan4ngs-preflight \
  --analysis-type somatic --variant-type snv_indel \
  --resources resources.json --output resources.somatic.lock.json
```

Use `--variant-type sv` for an SV resource lock. This hashes large graph/reference files and may take time. File checks do not certify caller compatibility or biological accuracy.

## 2. List samples and pair assignments

For matched FASTQ input:

```bash
cp examples/samples.somatic.fastq.csv samples.csv
cp examples/pairs.somatic.csv pairs.csv
```

`samples.csv`:

```csv
sample,sex,fastq_1,fastq_2,alignment
CASE01_T,auto,/data/CASE01_T.R1.fastq.gz,/data/CASE01_T.R2.fastq.gz,
CASE01_N,auto,/data/CASE01_N.R1.fastq.gz,/data/CASE01_N.R2.fastq.gz,
```

`pairs.csv`:

```csv
pair,tumor,normal
CASE01,CASE01_T,CASE01_N
```

For tumor-only input, include only the tumor in the sample sheet and leave the `normal` cell empty:

```bash
cp examples/samples.tumor_only.fastq.csv samples.csv
cp examples/pairs.tumor_only.csv pairs.csv
```

```csv
pair,tumor,normal
CASE02,CASE02_T,
```

Both designs may coexist in one pair sheet. Every sample must appear in exactly one role, and every pair ID must be unique. Shared normals or multiple tumors from one donor must currently be run separately. These checks happen before sample preparation. IDs allow letters, digits, `_`, `-` and `.`, and must start with a letter or digit.

Multi-lane FASTQs use semicolon-separated paths, with the same number and order of R1 and R2 lanes. Each sample is currently treated as **one merged library** for duplicate marking; independent libraries and UMI workflows need a library-aware extension. The `sex` column accepts the existing values but is not used to impose germline sex-chromosome genotypes in somatic calling.

For BAM/CRAM input, use `examples/samples.somatic.bam_cram.csv`, leaving both FASTQ columns empty:

```csv
sample,sex,fastq_1,fastq_2,alignment
CASE01_T,auto,,,/data/CASE01_T.bam
CASE01_N,auto,,,/data/CASE01_N.cram
```

BAM/CRAM is a read source: paired reads are extracted and remapped to the graph. Existing GRCh38 alignments are not passed directly to CHM13 callers. As in the existing preparation stage, unpaired/singleton reads are discarded, and original read-group/library labels are not retained. Already filtered BAMs cannot recover removed reads.

## 3. Run somatic calling

The same commands work for matched and tumor-only designs; `pairs.csv` determines the mode for each case.

**SNVs and indels — Mutect2**

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type snv_indel \
  --input_type fastq --input samples.csv --pairs pairs.csv \
  --resources resources.json \
  --process_cpus 24 --process_memory '160 GB' \
  --outdir results/somatic_snv_indel \
  -work-dir work/somatic_snv_indel -profile slurm -resume
```

**SVs — Manta**

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type sv \
  --input_type fastq --input samples.csv --pairs pairs.csv \
  --resources resources.json \
  --process_cpus 24 --process_memory '160 GB' \
  --outdir results/somatic_sv \
  -work-dir work/somatic_sv -profile slurm -resume
```

For a single Linux server, replace `-profile slurm` with `-profile local`. For BAM/CRAM, replace `--input_type fastq` with `--input_type bam_cram` and use the alignment sample sheet. Use distinct output/work directories for different analyses. Retain work directories for `-resume` and published FASTQ/chunk symlinks.

`--process_cpus` and `--process_memory` apply **per task**, not to the entire workflow. Tools use these requests for their supported threading/memory controls; not every subcommand can use every CPU. Manta executes locally inside its assigned Nextflow task, including on Slurm, without submitting a nested scheduler workflow. Mutect2 uses the requested PairHMM threads and a Java heap of 75% of task memory; BAM sort memory is budgeted per thread. Concurrent tasks require additional total capacity.

## 4. Understand the processing and outputs

Matched pairs use **normal-only KMC/haplotype sampling**. Tumor and normal reads are mapped to that same personalized graph. Tumor-only cases use the **full configured graph**, without diploid sampling from the tumor. Both paths retain compressed FASTQ chunks and stream decompression; uncompressed FASTQ and SAM intermediates are not written. BAM sorting requires disk intermediates, removed progressively after successful dependent steps.

Somatic BAM preparation projects with supplementary alignments enabled, changes only reference-coordinate names/tags, verifies contig lengths, converts equivalent `=`/`X` CIGAR operations to `M`, fixes mate metadata, sorts and **marks** duplicates. It retains supplementary alignments, SA tags, clipping and discordant-pair evidence present in the projection. It does not run germline steps 155, 160, 170, 181/182, or 210. Step 161 is not restored to the germline workflow. Final BAMs and duplicate metrics are published under `<outdir>/somatic/alignments/<sample>/`.

| Branch and design | Primary output under `<outdir>` | Interpretation |
|---|---|---|
| SNV/Indel, either design | `somatic/snv_indel/<pair>.mutect2/<pair>.filtered.vcf.gz` and `.tbi` | Mutect2 calls annotated by FilterMutectCalls; retains both PASS and filtered records. |
| SV, matched pair | `somatic/sv/<pair>.manta/results/variants/somaticSV.vcf.gz` and `.tbi` | Native somatic-scored Manta SV callset. |
| SV, tumor-only | `somatic/sv/<pair>.manta/results/variants/tumorSV.vcf.gz` and `.tbi` | **Unscored tumor-only SV candidates; not confirmed somatic variants.** |

Mutect2 output includes the unfiltered VCF, statistics, read-orientation model, and optional contamination tables. Filtering uses the learned orientation priors and, when supplied, contamination estimates. See the [GATK filtering documentation](https://gatk.broadinstitute.org/hc/en-us/articles/4409917406107-FilterMutectCalls).

Manta's other native results and statistics are retained in its run directory. Its default SV scoring starts at 50 bp; small-indel candidates are not automatically merged into Mutect2 output. Tumor-only SVs lack the matched-normal somatic scoring model. Manta does not replace a general copy-number analysis workflow. See the [Manta user guide](https://github.com/Illumina/manta/blob/master/docs/userGuide/README.md).

No additional VCF normalization, multiallelic splitting, genotype rewriting, PASS-only extraction or BND collapsing is applied. Each caller directory includes `provenance.json`; execution reports are in `<outdir>/pipeline_info/`. Graph projection and haplotype selection can affect novel SV and low-VAF evidence, so evaluate these effects with representative data rather than treating successful execution as evidence of accuracy.

## 5. Validation before scientific use

Freeze the exact source snapshot, tool/container versions and graph/reference checksums. Run representative matched tumor–normal material with an appropriate somatic truth set and inspect read evidence, sensitivity versus VAF and genomic context. HG002 germline FASTQs alone are not a somatic tumor–normal validation set. Purity, copy number, mosaicism and assay-specific error models are not inferred by this extension.

The included tests distinguish Nextflow stub scheduling, mock-caller command tests, and real HTSlib BAM/VCF operations. They do not provide real-caller runtime, CPU hours, peak memory, or somatic accuracy estimates.

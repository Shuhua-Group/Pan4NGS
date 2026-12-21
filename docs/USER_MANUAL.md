# Pan4NGS user guide

Pan4NGS is a Nextflow DSL2 workflow for germline and somatic variant analysis of human short-read whole genomes. It uses read k-mers to select haplotypes from the CHM13v2-anchored CPC2 pangenome and builds a personalized graph for each sample.

**Version:** 0.3.0 · **Platform:** Linux

Choose a route below. Steps 1–5 walk through DeepVariant or PanGenie with one sample. For other routes, use the linked guide and its configuration template. All routes take paired reads from gzipped FASTQ or BAM/CRAM files.

## Choose your analysis

| Analysis | Options | Resources and instructions |
|---|---|---|
| Germline SNV/Indel calling — DeepVariant | `--variant_type snv_indel` | Steps 1–5 below |
| Graph-panel SV/CNV genotyping — PanGenie | `--variant_type sv` | Steps 1–5 below |
| Germline SV discovery — Manta | `--variant_type sv_calling` | [Discovery guide](GERMLINE_DISCOVERY.md) |
| Autosomal CNV discovery — CNVnator | `--variant_type cnv` | [Discovery guide](GERMLINE_DISCOVERY.md) |
| Catalog-based STR genotyping — ExpansionHunter | `--variant_type str` | [Discovery guide](GERMLINE_DISCOVERY.md) |
| Manta + CNVnator + ExpansionHunter | `--variant_type discovery` | [Discovery guide](GERMLINE_DISCOVERY.md) |
| Somatic SNV/Indel — Mutect2 | `--analysis_type somatic --variant_type snv_indel` | [Somatic guide](SOMATIC_QUICK_START.md) |
| Somatic SV candidates — Manta | `--analysis_type somatic --variant_type sv` | [Somatic guide](SOMATIC_QUICK_START.md) |

Germline is the default. `sv` means PanGenie genotyping in germline mode and Manta candidates in somatic mode. Somatic runs require a case sheet with `normal` empty. Run branches separately, or use `discovery` to run the three germline discovery/repeat branches together. Do not use the baseline DeepVariant resource template unchanged for the new callers; their guides specify the required templates and files.

## Before you start

For the DeepVariant/PanGenie quick start, you need:

- A Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17, Python ≥3.9, Bash, gzip, GNU `split` and `pigz`.
- Singularity or Apptainer, with the tool images listed in [the resource template](../examples/resources.json).
- A CHM13v2 reference FASTA, CPC2 GBZ and matching haplotype index. DeepVariant also needs a sequence dictionary, a cleaned reference FASTA and a PAR BED file.
- Paired-end FASTQ files, or GRCh38-aligned BAM/CRAM files from which paired reads can be extracted.

Download the CHM13v2-based CPC2 graph from [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). Use a matching GBZ and haplotype index from the same resource set. Reference files, container images and sequencing reads are supplied separately; replace all example paths with paths to your actual files. See the [resource preparation guide](../resources/README.md) for the required files and checksum checks.

The default request is **24 CPUs and 160 GB RAM per task**. Confirm that your cluster allows these requests. A local server must have capacity for concurrently running tasks as well as enough disk space for reads, alignments and work files.

## 1. Get Pan4NGS

For the complete Pan4NGS 0.3.0 workflow, use the [Zenodo archive](https://doi.org/10.5281/zenodo.25198909) (commit [`9d2448e`](https://github.com/Shuhua-Group/Pan4NGS/tree/9d2448e3cf41ffbe021bf860ca0462ce5ad0e741)) or clone `main` as shown below. The GitHub tag `v0.3.0` predates the germline discovery and somatic workflows.

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-* bin/run-snv-indel bin/run-sv
```

To use the exact Zenodo snapshot in a fresh clone, run `git checkout --detach 9d2448e3cf41ffbe021bf860ca0462ce5ad0e741`. Run `git rev-parse HEAD` to record the commit you use.

If you downloaded the ZIP, extract it, enter the directory containing `main.nf` and run the `chmod` command above. Record the DOI and commit `9d2448e` with your results.

Run the remaining commands from the directory containing `main.nf`.

Check the programs available on the machine where you launch the workflow:

```bash
nextflow -version
java -version
python3 --version
singularity --version
```

If you use Apptainer, run `apptainer --version` instead of the last command and set `runtime` to `apptainer` in step 2. The same container runtime must be available on the compute nodes.

## 2. Point Pan4NGS to your references and tools

Copy **one** template, according to your input:

```bash
# FASTQ or BAM input
cp examples/resources.json resources.json
```

For a run containing CRAM files, use this template instead:

```bash
cp examples/resources.bam_cram.json resources.json
```

Open `resources.json` in a text editor. Replace every `/absolute/...` placeholder with an existing absolute path on your server. Keep JSON strings in double quotes and do not add comments or trailing commas.

| Setting | What to provide |
|---|---|
| `ref` | Uncompressed CHM13v2 FASTA with a matching `.fai`. DeepVariant also requires a `.dict`. For `chm13v2.0.fa`, provide `chm13v2.0.fa.fai` and `chm13v2.0.dict`. |
| `ref_clean` | DeepVariant only. Use the same contig identifiers, sequences and coordinates as `ref`, with an adjacent `.fai`. The same FASTA can serve both roles. |
| `graph_gbz`, `graph_hapl` | GBZ and haplotype index from the same graph resource set. |
| `par_bed` | DeepVariant only. Supply PAR intervals in CHM13v2 coordinates. |
| `input_cram_ref` | For CRAM: the exact GRCh38 FASTA used to encode the file, plus its `.fai`. For FASTQ/BAM-only runs: `null`. |
| `runtime` | `singularity` or `apptainer`. |
| `images` | Local SIF files for the tools used by your route. Omitted image entries use executables on the compute node. DeepVariant and GATK3 require the paths specified below. |
| `bind` | Comma-separated directories containing your references, graph and reads, for example `/data/reference,/data/graph,/data/reads`. |

For your first run, keep the other settings from the template **if they match your resource set**. In particular, `path_prefix` must match the graph's reference paths (the supplied example uses `CHM13#0#`), and chromosome names must match the FASTA and graph. Ask the resource provider to confirm these settings if you are unsure.

For GATK3, choose one installation method.

- **Container** — Set `images.gatk3` to an image containing `/usr/GenomeAnalysisTK.jar`.
- **Local installation** — Omit `images.gatk3`. Set `gatk3_jar` and `gatk3_java` at the top level of the resource JSON to absolute paths to the GATK3 JAR and a compatible Java executable on the compute nodes. Keep the Java runtime used to launch Nextflow separate.

The DeepVariant image must contain `/opt/deepvariant/bin/run_deepvariant` and support `--haploid_contigs` and `--par_regions_bed`.

Check JSON syntax after editing:

```bash
python3 -m json.tool resources.json > /dev/null
```

No output means the JSON syntax is valid. File existence and tool compatibility still need to be checked. Only resources relevant to the selected branch are required. Files on compute nodes must be accessible to the container runtime.

Record and check your resource snapshot before launching (use `--variant-type sv` for PanGenie):

```bash
python3 bin/pan4ngs-preflight --resources resources.json \
  --variant-type snv_indel --output resources.lock.json
```

Preflight records file hashes and checks reference names, lengths and PAR bounds where applicable. Nextflow checks inputs at launch but does not repeat the checksum scan. Archive a separate lock for each analysis and variant type. To verify a previous DeepVariant run, use a new output file.

```bash
python3 bin/pan4ngs-preflight --resources resources.json \
  --variant-type snv_indel --verify-lock resources.lock.json \
  --output resources.rechecked.json
```

Confirm that the GBZ, haplotype index and reference belong to the same graph build. Check the tool paths and commands on a compute node.

**Coordinate rule:** Pan4NGS generates CHM13v2-coordinate results. BAM/CRAM files supply paired reads. The workflow extracts reads and discards singletons. Alignment-based callers remap the reads. PanGenie uses the paired reads directly. No existing variant calls are lifted over.

## 3. List your sample and read files

Create `samples.csv` using the example for your input. Replace the example paths with your actual file paths and use one row per sample.

### Paired-end FASTQ

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,/data/reads/HG002.R1.fastq.gz,/data/reads/HG002.R2.fastq.gz,
```

Keep the final comma to leave `alignment` empty. Supply each gzipped FASTQ once per sample. Check mate counts and read order before starting. For multiple lanes, list R1 files and matching R2 files in the same order, separated by semicolons:

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,/data/L1.R1.fastq.gz;/data/L2.R1.fastq.gz,/data/L1.R2.fastq.gz;/data/L2.R2.fastq.gz,
```

### BAM or CRAM

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,,,/data/alignments/HG002.GRCh38.bam
```

For CRAM, replace the BAM path with your `.cram` path and configure `input_cram_ref` in step 2. BAM and CRAM can be listed together in one run.

Keep the header exactly as shown. Use unique sample names containing letters, numbers, underscores, hyphens or periods, starting with a letter or number. Use `sex=auto` for read-based routing, or `male` / `female` for an explicit override. DeepVariant and ExpansionHunter record inferred and selected labels in `<sample>.sex.json`. PanGenie, Manta, CNVnator and Mutect2 do not use this label for genotype routing. If automatic inference is unresolved, review the counts and supply an explicit label; the run stops instead of assuming female. Use a separate run for FASTQ inputs and BAM/CRAM inputs.

## 4. Choose a workflow and run it

Use the exact option names below. For example, resource checks use `--variant-type` and Nextflow uses `--variant_type`.

| Nextflow option | Value |
|---|---|
| `--analysis_type` | `germline` (default) or `somatic` |
| `--variant_type` | Required. Choose a value from the analysis table above. |
| `--input_type` | `fastq` or `bam_cram` |
| `--input`, `--resources` | Sample CSV and resource JSON for this run |
| `--pairs` | Required only in somatic mode. Leave `normal` empty. |
| `--outdir` | Results directory. Default is `results`. Use separate directories for different runs. |
| `--process_cpus`, `--process_memory` | Per-task defaults are `24` and `'160 GB'`. KMC needs at least 80 GB of task memory for the example `kmc_ram` of 64. |

Choose the command for your input and analysis. These examples submit tasks to **Slurm**. On a single Linux server, replace `-profile slurm` with `-profile local`.

### SNV/Indel calling from FASTQ

```bash
nextflow run main.nf \
  --variant_type snv_indel --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/snv_indel \
  -work-dir work -profile slurm -resume
```

### SNV/Indel calling from BAM/CRAM

```bash
nextflow run main.nf \
  --variant_type snv_indel --input_type bam_cram \
  --input samples.csv --resources resources.json \
  --outdir results/snv_indel \
  -work-dir work -profile slurm -resume
```

### PanGenie genotyping from FASTQ

```bash
nextflow run main.nf \
  --variant_type sv --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/pangenie \
  -work-dir work -profile slurm -resume
```

### PanGenie genotyping from BAM/CRAM

```bash
nextflow run main.nf \
  --variant_type sv --input_type bam_cram \
  --input samples.csv --resources resources.json \
  --outdir results/pangenie \
  -work-dir work -profile slurm -resume
```

The `sv` option selects PanGenie graph-panel genotyping, including SVs and CNVs represented in the CPC2-derived panel. Its native VCF can also contain panel SNVs and indels. CNV genotyping here refers to graph-represented variant alleles; the workflow does not independently estimate absolute copy number. The sampled panel is a subset of the CPC2 allele space, so an allele absent from that panel has not been evaluated by PanGenie. Check the sample’s `.panel.json` and panel VCF before comparing genotypes across samples.

If your cluster requires a partition or account, create `site.config` with your own values:

```groovy
process {
    queue = 'YOUR_PARTITION'
    clusterOptions = '--account=YOUR_ACCOUNT'
}
```

Add `-c site.config` to your command. Omit settings your cluster does not require. Keep the launch session running, or use your site's usual persistent-session or batch-submission method.

## 5. Find your results

Wait for Nextflow to finish successfully, then check the output for your sample. For the example commands above:

| Analysis | Main result |
|---|---|
| SNV/Indel | `results/snv_indel/182.dv_post_process/HG002.WGS.final.vcf.gz` and `.tbi` |
| PanGenie | `results/pangenie/210.pangenie/HG002_genotyping.vcf` |

For discovery and somatic result paths, see the [discovery output table](GERMLINE_DISCOVERY.md) and [somatic output table](SOMATIC_QUICK_START.md#4-read-the-outputs).

Replace `HG002` with the sample name in your CSV. Each run also writes execution reports, a timeline and task trace under `<outdir>/pipeline_info/`. Check the sample names, contigs and record counts in each VCF.

The PanGenie file retains the native multiallelic genotyping output. If your downstream analysis needs compressed/indexed, normalized or size-filtered variants, create those as separate derived files.

**Keep `work/` while you need to resume the run.** Published combined FASTQs and chunks are symlinks into work storage. If you need to retain them after cleanup, copy them to permanent storage with symlinks dereferenced first.

## If a run stops

Fix the reported problem, then rerun the same launch command with `-resume`, keeping the same work directory. Nextflow can reuse eligible completed tasks.

| What you see | What to check |
|---|---|
| `nextflow: command not found` | Activate the environment containing Nextflow. |
| `Permission denied` for `pan4ngs-stage` | Run the `chmod +x` command in step 1. |
| Missing or invalid `variant_type` / `input_type` | Copy both selection options from the matching command in step 4. |
| Missing file or resource setting | Check `resources.json` and the CSV for placeholders, spelling and absolute paths. |
| FASTQ/alignment input mismatch | FASTQ rows need R1/R2 and an empty alignment field; BAM/CRAM rows need empty R1/R2 fields. |
| Unequal lane counts | Supply one matching R2 file for each R1 file, in the same order. |
| CRAM decoding error | Confirm the exact encoding FASTA and its `.fai`; a different GRCh38 FASTA may not work. |
| Container cannot access a file | Check `runtime`, image paths, directory permissions and `bind` on compute nodes. |
| Slurm job rejected or pending | Check partition, account, CPU/memory limits and available capacity. |
| Task failed or was killed | Read `.nextflow.log` and the failed task's `.command.err` / `.command.log` in the work directory; check memory and disk space. |

When asking for help, include your Pan4NGS commit/tag, launch command, software versions and relevant error text. Remove private sample identifiers and credentials before sharing logs.

## Optional: use public HG002 reads

These paired Illumina NovaSeq PCR-free 30× WGS FASTQs provide a full-size example. Together they are approximately **52.3 GB compressed**; allow additional space for combined reads, chunks, alignments and Nextflow work files.

```bash
mkdir -p inputs/HG002
wget -c -P inputs/HG002 https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseq/wgs_pcr_free/30x/HG002.novaseq.pcr-free.30x.R1.fastq.gz
wget -c -P inputs/HG002 https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseq/wgs_pcr_free/30x/HG002.novaseq.pcr-free.30x.R2.fastq.gz
```

Put the absolute paths to these two files into the FASTQ sample sheet in step 3. You still need the references and tool images from step 2.

## Workflow and additional settings

![Pan4NGS workflow with two germline columns (SV/CNV/STR and SNV/indel) and one tumor-only somatic column (SNV/indel and SV candidates)](images/pan4ngs-workflow.svg)

Each run follows one selected route. The `discovery` option runs Manta, CNVnator and ExpansionHunter in parallel after preparing their shared evidence BAM.

All routes share read preparation, k-mer counting and graph sampling:

1. **Prepare reads.** Combine paired FASTQs or extract paired reads from BAM/CRAM, then create compressed read chunks.
2. **Count read k-mers.** KMC counts k-mers from each sample's combined paired-end reads and exports KFF; the default k-mer length is 29.
3. **Sample CPC2 haplotypes.** `vg haplotypes --include-reference --diploid-sampling` uses the KFF, CPC2 GBZ and matching haplotype index to produce a sample-specific GBZ. This personalizes CPC2 rather than assembling a new graph from reads.

**PanGenie** skips read alignment. `vg deconstruct -L 0.75` produces the graph VCF. The workflow renames reference contigs, selects configured chromosomes, removes sites with more than 20% missing genotypes and excludes the configured graph sample. It removes sites with no remaining alternate allele and trims unused alleles. Check the resulting panel and `<sample>.panel.json` before comparing genotypes across samples. The panel VCF determines whether a locus was tested. A missing panel allele must not be coded as homozygous reference. PanGenie-index builds the index from the panel and `ref`. PanGenie genotypes the combined reads from both mates.

**All alignment-based routes** build distance/minimizer indices, map read chunks with Giraffe, combine the GAMs, and project alignments into CHM13v2 coordinates. Preparation then depends on the caller:

| Route | Alignment preparation | Analysis/output |
|---|---|---|
| Germline SNV/Indel | Sex routing, chromosome splitting, left alignment and ABRA2 | DeepVariant; concatenate chromosome VCFs |
| Germline SV/CNV/STR | Supplementary/SA-aware projection, mate repair, sorting and duplicate marking | Parallel Manta/CNVnator/ExpansionHunter branches; separate native outputs |
| Somatic SNV/Indel | Shared SNV surjection, chromosome splitting and left alignment, then GATK MarkDuplicates | Per-chromosome Mutect2, orientation model and filtering; combined filtered and final selected VCFs |
| Somatic SV | Supplementary/SA-aware projection, mate repair, sorting and duplicate marking | Manta SV candidates without somatic scores |

The germline DeepVariant route skips duplicate marking. GATK3 RealignerTargetCreator identifies intervals, BEDTools extends them by `expansion_bases` and ABRA2 realigns the reads. For both small-variant routes, the sample identifier supplies the read-group ID. Record the original sequencing platform separately. Somatic Mutect2 does not use ABRA2. The SV evidence paths do not use left alignment or ABRA2. CNVnator uses primary, nonduplicate autosomal depth reads; ExpansionHunter evaluates supplied catalog loci. See the branch guides for resources, commands, result paths and interpretation.

<details>
<summary>CPU, memory and resource defaults</summary>

Tasks request 24 CPUs and 160 GB by default. Override scheduler requests by adding `--process_cpus 24 --process_memory '160 GB'` to the launch command, or use process-specific settings in a site configuration.

PanGenie indexing and genotyping follow the allocated CPU count. Chunk compression uses up to 4 threads, capped by the CPU allocation. GAM concatenation copies bounded-size blocks. The memory option changes the scheduler request; KMC has a separate `kmc_ram` setting that must use no more than 80% of the task memory.

Other template defaults include 20,000,000 read pairs per chunk, k-mer length 29, KMC RAM setting 64 and realignment target expansion of 160 bases. `exclude_graph_sample: "GRCh38"` removes that graph sample during panel preparation; it does not choose the output assembly.

</details>

<details>
<summary>Sex-chromosome processing</summary>

The germline DeepVariant branch derives a routing label from mapped chrX/chrY read counts. With a positive chrX count and a recorded chrY count (including zero), it rounds chrY/chrX to three decimal places and labels the sample `male` if the rounded value exceeds 0.02; otherwise the label is `female`. If chrX has no mapped reads or either chromosome count is unavailable, automatic routing is unresolved and fails; an explicit sample-sheet override is recorded.

The male route calls chrX and chrY with DeepVariant haploid-contig and CHM13v2 PAR settings. Final concatenation preserves DeepVariant GT and likelihood fields, including PAR calls; it does not rewrite genotype strings. The female route calls diploid chrX and omits chrY. All expected chromosome VCFs must be present and nonempty; a missing or zero-read expected chromosome stops the run. The final completeness JSON records the configured expected and observed set.

PanGenie is a diploid genotyper. Interpretation of chrX/chrY/chrM and CNV dosage has not been qualified for the pending resource set. The legacy configured contig list is retained; inspect actual panel/output ploidy before interpreting those contigs. Panel QC JSON records sampled panel samples, per-contig record counts, alternate-allele counts and unvalidated ploidy contigs. Structural checks reject symbolic, overlapping, unsorted or unphased nonmissing records before PanGenie. chrM in the DeepVariant branch is retained for compatibility but is not a validated mitochondrial/heteroplasmy workflow.

</details>

<details>
<summary>Intermediate outputs</summary>

Paths below are relative to `--outdir`.

| Directory | Contents |
|---|---|
| `110.fastq_prep/<sample>/` or `111.cram_prep/<sample>/` | Combined FASTQs and chunks (symlinks to work storage) |
| `120.kmc/` | K-mer KFF files |
| `130.haplotype/` | Personalized GBZ for all routes. Only alignment-based routes build distance and minimizer indices |
| `140.giraffe/` | Merged GAM alignments |
| `150.surject/` | Sorted projected BAM and index for DeepVariant or Mutect2 |
| `155.sex_detect/` | Selected sex-routing labels and count/override JSON |
| `170.abra2/` | Realigned chromosome BAMs |
| `180.dv_autosomes/` | Autosomal and chrM VCF/gVCF files |
| `181.dv_sex_chr/` | Sex-chromosome VCF/gVCF files |
| `182.dv_post_process/` | Final SNV/Indel VCF, index and completeness JSON |
| `200.vg_genotype/` | Graph VCF, PanGenie input panel and panel sample/allele QC JSON |
| `210.pangenie/` | Native PanGenie VCF |
| `germline/alignments/<sample>/` | Evidence BAM, index, duplicate metrics and projection provenance |
| `germline/sv_calling/`, `germline/cnv/`, `germline/str/` | Native outputs and provenance by caller |
| `somatic/preparation/` | Chromosome-level left alignments, duplicate-marked BAMs and metrics |
| `somatic/snv_indel/` | Chromosome results, combined VCFs and chromosome status |
| `somatic/alignments/<sample>/`, `somatic/sv/` | Manta evidence BAM, duplicate metrics, provenance and unscored SV candidates |

</details>

<details>
<summary>Developer checks and reproducibility</summary>

```bash
python3 -m pip install -r requirements-test.txt
python3 -m unittest discover -s tests -v
python3 tests/check_input_modes.py --nextflow nextflow --output /tmp/pan4ngs-stub-tests
```

The integration-test output directory must not already exist. These commands cover unit/semantic checks and baseline germline routing; the [validation record](VALIDATION.md#reproduce-engineering-tests) lists the additional somatic and discovery checks. These checks use synthetic inputs and mock callers.

Record Pan4NGS 0.3.0 and the exact Git commit for each run. The [change log](../CHANGELOG.md) identifies the source snapshots.

For reproducible analyses, save the reference and container checksums, software versions, resource JSON, sample sheet, site configuration, launch command and execution reports.

</details>

See [workflow checks](VALIDATION.md) for the test environment and the scope of each check.

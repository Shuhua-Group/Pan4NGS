# Pan4NGS user guide

**Somatic extension:** matched tumor–normal and tumor-only SNV/Indel (Mutect2) and SV (Manta) are available with `--analysis_type somatic`. See the [somatic quick start](SOMATIC_QUICK_START.md). The somatic extension is a development implementation and has not undergone real tumor-data validation. The instructions below describe the existing germline workflow.

Pan4NGS is a Nextflow DSL2 pipeline for germline SNV/Indel calling and genotyping of SVs and CNVs represented in the CHM13v2-anchored CPC2 pangenome. Starting from paired-end FASTQ or GRCh38-aligned BAM/CRAM read sources, it builds sample-specific pangenome graphs, calls SNVs and indels with DeepVariant, and genotypes graph-represented SVs and CNVs with PanGenie, reporting variants in CHM13v2 coordinates.

**Version:** 0.4.0-dev development snapshot · **Platform:** Linux

For your first run, start with one sample and follow steps 1–5. You will create two files: `resources.json` (reference and software paths) and `samples.csv` (your reads).

## Before you start

You need:

- A Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17, Python ≥3.9, Bash, gzip, GNU `split` and `pigz`.
- Singularity or Apptainer, with the tool images listed in [the resource template](../examples/resources.json).
- A matching **CHM13v2 resource set**: reference FASTA, cleaned reference FASTA, pangenome GBZ, haplotype index and PAR BED.
- Paired-end FASTQ files, or GRCh38-aligned BAM/CRAM files from which paired reads can be extracted.

Download the CHM13v2-based CPC2 graph from [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). Use a matching GBZ and haplotype index from the same resource set. Reference files, container images and sequencing reads are supplied separately; replace all example paths with paths to your actual files. See the [resource preparation guide](../resources/README.md) for the required files and checksum checks.

The default request is **24 CPUs and 160 GB RAM per task**. Confirm that your cluster allows these requests. A local server must have capacity for concurrently running tasks as well as enough disk space for reads, alignments and work files.

## 1. Get Pan4NGS

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-stage bin/pan4ngs-somatic bin/run-snv-indel bin/run-sv
```

Run the remaining commands from this directory. If cloning a private repository fails, sign in to GitHub with an account that has access.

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
| `ref` | CHM13v2 FASTA, plus matching `.fai` and `.dict` files. For `chm13v2.0.fa`, provide `chm13v2.0.fa.fai` and `chm13v2.0.dict`. |
| `ref_clean` | Cleaned CHM13v2 FASTA with the same coordinates, plus its `.fai`. |
| `graph_gbz`, `graph_hapl` | GBZ and haplotype index from the same graph resource set. |
| `par_bed` | PAR intervals in CHM13v2 coordinates. |
| `input_cram_ref` | For CRAM: the exact GRCh38 FASTA used to encode the file, plus its `.fai`. For FASTQ/BAM-only runs: `null`. |
| `runtime` | `singularity` or `apptainer`. |
| `images` | Existing SIF image paths for every tool listed in the template. |
| `bind` | Comma-separated directories containing your references, graph and reads, for example `/data/reference,/data/graph,/data/reads`. |

For your first run, keep the other settings from the template **if they match your resource set**. In particular, `path_prefix` must match the graph's reference paths (the supplied example uses `CHM13#0#`), and chromosome names must match the FASTA and graph. Ask the resource provider to confirm these settings if you are unsure.

The GATK3 image must contain `/usr/GenomeAnalysisTK.jar`. The DeepVariant image must contain `/opt/deepvariant/bin/run_deepvariant` and support `--haploid_contigs` and `--par_regions_bed`.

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

This checks file identities and reference/PAR intervals; it does not certify graph compatibility or biological accuracy.

**Coordinate rule:** Pan4NGS generates CHM13v2-coordinate results. GRCh38 BAM/CRAM inputs supply reads that are extracted and remapped to the graph.

## 3. List your sample and read files

Create `samples.csv` using the example for your input. Replace the example paths with your actual file paths and use one row per sample.

### Paired-end FASTQ

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,/data/reads/HG002.R1.fastq.gz,/data/reads/HG002.R2.fastq.gz,
```

Keep the final comma: the `alignment` column is empty. For multiple lanes, list R1 files and matching R2 files in the same order, separated by semicolons:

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

Keep the header exactly as shown. Use unique sample names containing letters, numbers, underscores, hyphens or periods, starting with a letter or number. Use `sex=auto` for read-based routing, or `male` / `female` for an explicit override. The workflow records both inferred and selected labels in `<sample>.sex.json`. If automatic inference is unresolved, review the counts and supply an explicit label; the run stops instead of assuming female. Use a separate run for FASTQ inputs and BAM/CRAM inputs.

## 4. Choose a workflow and run it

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

The `sv` option selects PanGenie graph-panel genotyping, including SVs and CNVs represented in the CPC2-derived panel. Its native VCF can also contain panel SNVs and indels. CNV genotyping here refers to graph-represented variant alleles; the workflow does not independently estimate absolute copy number. The sampled panel is a subset of the CPC2 allele space, so an allele absent from that panel has not been evaluated by PanGenie. Validate panel membership and CNV-specific performance before making broader claims.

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

Replace `HG002` with the sample name in your CSV. Each run also writes execution reports, a timeline and task trace under `<outdir>/pipeline_info/`. Successful task completion confirms execution; assess the variants using your study's validation procedure.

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

![Pan4NGS workflow](images/pan4ngs-workflow.svg)

The diagram shows data dependencies. PanGenie uses the personalized graph and paired reads directly. Mapping-index construction and Giraffe mapping run only in the SNV/Indel branch.

Both branches share read preparation, k-mer counting and graph sampling:

1. **Count read k-mers.** KMC counts k-mers from each sample’s combined paired-end reads and exports a KFF file. The default k-mer length is 29.
2. **Select CPC2 haplotypes.** `vg haplotypes` uses the sample KFF together with the CPC2 GBZ and matching haplotype index, with `--include-reference` and `--diploid-sampling`, to produce a sample-specific GBZ. This personalizes an existing CPC2 graph rather than assembling a new graph from reads.
3. **Build mapping indices (SNV/Indel only).** `vg index` creates the distance index (`.dist`), and `vg minimizer` creates the minimizer index (`.min`) for that GBZ.
4. **Map the reads (SNV/Indel only).** `vg giraffe` maps paired-read chunks to the personalized graph; the chunk GAMs are concatenated.

The SNV/Indel branch continues with surjection, per-chromosome alignment processing and DeepVariant. The PanGenie branch derives a variant panel from the personalized GBZ and genotypes the combined reads.

<details>
<summary>CPU, memory and resource defaults</summary>

Tasks request 24 CPUs and 160 GB by default. Override scheduler requests by adding `--process_cpus 24 --process_memory '160 GB'` to the launch command, or use process-specific settings in a site configuration.

PanGenie indexing and genotyping follow the allocated CPU count. Chunk compression uses up to 4 threads, capped by the CPU allocation. GAM concatenation copies bounded-size blocks. The memory option changes the scheduler request; KMC has a separate `kmc_ram` setting that must use no more than 80% of the task memory.

Other template defaults include 20,000,000 read pairs per chunk, k-mer length 29, KMC RAM setting 64 and realignment target expansion of 160 bases. `exclude_graph_sample: "GRCh38"` removes that graph sample during panel preparation; it does not choose the output assembly.

</details>

<details>
<summary>Sex-chromosome processing</summary>

The SNV/Indel branch derives a routing label from mapped chrX/chrY read counts. With both counts positive, it rounds chrY/chrX to three decimal places and labels the sample `male` if the rounded value exceeds 0.02; otherwise the label is `female`. If chrX has no mapped reads or either chromosome count is unavailable, automatic routing is unresolved and fails; an explicit sample-sheet override is recorded.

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
| `130.haplotype/` | Personalized GBZ, distance and minimizer indices |
| `140.giraffe/` | Merged GAM alignments |
| `150.surject/` | Sorted surjected BAM and index |
| `155.sex_detect/` | Selected sex-routing labels and count/override JSON |
| `170.abra2/` | Realigned chromosome BAMs |
| `180.dv_autosomes/` | Autosomal and chrM VCF/gVCF files |
| `181.dv_sex_chr/` | Sex-chromosome VCF/gVCF files |
| `182.dv_post_process/` | Final SNV/Indel VCF, index and completeness JSON |
| `200.vg_genotype/` | Graph VCF, PanGenie input panel and panel sample/allele QC JSON |
| `210.pangenie/` | Native PanGenie VCF |

</details>

<details>
<summary>Developer checks and reproducibility</summary>

```bash
python3 -m pip install -r requirements-test.txt
python3 -m unittest discover -s tests -v
python3 tests/check_input_modes.py --nextflow nextflow --output /tmp/pan4ngs-stub-tests
```

The integration-test output directory must not already exist. These checks include HTSlib-backed VCF preservation tests and stub workflow routing. They do not run vg/DeepVariant/PanGenie on real WGS reads or establish biological accuracy.

Version 0.3.0 is retained across private development corrections. Record the exact Git commit as well as the version; see the [change log](../CHANGELOG.md).

For reproducible analyses, save the source commit/tag, reference and container checksums, software versions, resource JSON, sample sheet, site configuration, launch command and execution reports.

</details>

For the tested software environment and outstanding biological validation, see [validation status](VALIDATION.md).

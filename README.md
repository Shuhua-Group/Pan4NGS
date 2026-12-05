# Pan4NGS

Pan4NGS is a Nextflow DSL2 pipeline for germline SNV/Indel calling and genotyping of SVs and CNVs represented in the CHM13v2-anchored CPC2 pangenome. Starting from paired-end FASTQ or GRCh38-aligned BAM/CRAM read sources, it builds sample-specific pangenome graphs, calls SNVs and indels with DeepVariant, and genotypes graph-represented SVs and CNVs with PanGenie, reporting variants in CHM13v2 coordinates.

![Pan4NGS workflow](docs/images/pan4ngs-workflow.svg)

Read k-mers counted with KMC guide haplotype sampling from CPC2 using `vg haplotypes`, producing a sample-specific GBZ graph; distance and minimizer indices are then built for read mapping.

## Get started

**Version 0.3.0 · pre-release.** Use a Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17 and Python ≥3.9. You also need matching CHM13v2 graph/reference resources and the configured bioinformatics tools or container images; the CPC2/reference/container set is **pending release** ([resource status](resources/README.md)).

### 1. Get the pipeline

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-stage bin/run-snv-indel bin/run-sv
```

### 2. Configure your resources and reads

For paired-end FASTQ input:

```bash
cp examples/resources.json resources.json
cp examples/samples.fastq.csv samples.csv
```

Edit both files to use your actual absolute paths. In `resources.json`, configure the references, graph, container images, runtime and bind directories. In `samples.csv`, use one row per sample:

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,/data/reads/HG002.R1.fastq.gz,/data/reads/HG002.R2.fastq.gz,
```

Use `sex=auto` for read-based routing, or `male`/`female` for an explicit override, and leave `alignment` empty. Check the JSON syntax:

```bash
python3 -m json.tool resources.json > /dev/null
```

See the [user guide](docs/USER_MANUAL.md#2-point-pan4ngs-to-your-references-and-tools) for required reference files and container setup, and the [sample-sheet instructions](docs/USER_MANUAL.md#3-list-your-sample-and-read-files) for multi-lane FASTQ and BAM/CRAM input.

### 3. Run your analysis

Choose one branch. These examples use Slurm; replace `-profile slurm` with `-profile local` on a single Linux server.

**Germline SNV/Indel calling**

```bash
nextflow run main.nf \
  --variant_type snv_indel --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/snv_indel \
  -work-dir work -profile slurm -resume
```

**PanGenie graph-panel genotyping**

```bash
nextflow run main.nf \
  --variant_type sv --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/pangenie \
  -work-dir work -profile slurm -resume
```

The default request is **24 CPUs and 160 GB RAM per task**. For Slurm account/partition configuration, BAM/CRAM launch commands and resource adjustments, follow the [user guide](docs/USER_MANUAL.md#4-choose-a-workflow-and-run-it).

### 4. Find your results

| Analysis | Main result for sample `HG002` |
|---|---|
| SNV/Indel | `results/snv_indel/182.dv_post_process/HG002.WGS.final.vcf.gz` and `.tbi` |
| PanGenie | `results/pangenie/210.pangenie/HG002_genotyping.vcf` |

PanGenie retains the native graph-panel VCF, which may contain SNVs, indels and SVs. Execution reports are under `<outdir>/pipeline_info/`. Keep `work/` while using `-resume`; published combined FASTQs and chunks are symlinks into work storage.

For troubleshooting and complete usage instructions, see the **[Pan4NGS user guide](docs/USER_MANUAL.md)**.

## Project information

Full-scale HG002 validation is pending the resource release. Software version **0.3.0** is retained; record the exact Git commit for each run ([change log](CHANGELOG.md)).

Software checks and remaining validation requirements are listed in [validation status](docs/VALIDATION.md).

Licensed under [MIT](LICENSE). Software citation metadata are provided in [CITATION.cff](CITATION.cff).

The earlier [CPC-graph-based-NGS-pipeline](https://github.com/Shuhua-Group/CPC-graph-based-NGS-pipeline) repository contains the legacy Snakemake alpha workflow. Pan4NGS is the Nextflow implementation maintained here.

Developer checks and reproducibility notes are included in the [user guide](docs/USER_MANUAL.md#workflow-and-additional-settings).

# Pan4NGS

Pan4NGS is a Nextflow DSL2 pipeline built on the CPC2 pangenome, anchored to CHM13v2 reference coordinates, for germline and somatic short-read variant analysis. Starting from paired-end FASTQ or GRCh38-aligned BAM/CRAM read sources, it supports DeepVariant germline SNV/Indel calling, PanGenie graph-panel SV/CNV genotyping, Manta germline SV discovery, CNVnator autosomal CNV discovery, ExpansionHunter catalog-based repeat-length genotyping, and Mutect2/Manta tumor-only somatic analysis, reporting results in CHM13v2 coordinates.

![Pan4NGS workflow](docs/images/pan4ngs-workflow.svg)


## Choose an analysis

| Analysis | Command options | Guide |
|---|---|---|
| Germline SNV/Indel | `--variant_type snv_indel` | [User manual](docs/USER_MANUAL.md) |
| Graph-panel SV/CNV genotypes | `--variant_type sv` | [User manual](docs/USER_MANUAL.md) |
| Germline SV discovery | `--variant_type sv_calling` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Autosomal CNV discovery | `--variant_type cnv` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Repeat-length genotyping | `--variant_type str` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| All three discovery/repeat branches | `--variant_type discovery` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Tumor-only SNV/Indel or SV | `--analysis_type somatic --variant_type snv_indel` or `sv` | [Somatic quick start](docs/SOMATIC_QUICK_START.md) |

Each sample uses k-mer-guided CPC2 haplotype sampling to build a personal graph before Giraffe mapping; tumor-only retains this common preparation. Germline is the default analysis. Development extensions have engineering checks; production-tool and biological validation remain outstanding. ExpansionHunter requires a separately validated CHM13 catalog. Tumor-only Manta outputs are candidates rather than somatic-scored calls.

## Get started

**Version 0.4.0-dev · development snapshot.** Use a Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17 and Python ≥3.9. Download the CHM13v2-based CPC2 graph from [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). You also need matching reference files, a haplotype index and the configured tools or container images; see the [resource guide](resources/README.md).

### 1. Get the pipeline

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-stage bin/pan4ngs-somatic bin/pan4ngs-discovery bin/run-snv-indel bin/run-sv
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

## Citation

Record the exact development snapshot or Git commit used. The following DOI identifies the archived **0.3.0 germline release**, not the 0.4.0-dev somatic extension:

> Pan4NGS contributors. (2026). *Pan4NGS* (version 0.3.0). Zenodo. [https://doi.org/10.5281/zenodo.25198909](https://doi.org/10.5281/zenodo.25198909)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25198909.svg)](https://doi.org/10.5281/zenodo.25198909)

Machine-readable citation information is available in [CITATION.cff](CITATION.cff). The code is distributed under the [MIT license](LICENSE).

## Contact

Correspondence and requests for materials should be addressed to **Prof. Shuhua Xu** ([xushua@fudan.edu.cn](mailto:xushua@fudan.edu.cn)). For technical questions and bug reports, please contact **Dr. Xia Tang** ([tangxia@fudan.edu.cn](mailto:tangxia@fudan.edu.cn)) or **Mr. Yu Chai** ([chaim_cy@163.com](mailto:chaim_cy@163.com)).

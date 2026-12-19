# Pan4NGS

Pan4NGS is a Nextflow DSL2 pipeline built on the CHM13v2-anchored CPC2 pangenome for germline and tumor-only somatic variant analysis. It uses read k-mers to sample CPC2 haplotypes and build a sample-specific graph from paired-end FASTQ or GRCh38-aligned BAM/CRAM read sources, supporting germline SNV/Indel calling, graph-panel SV/CNV genotyping, alignment-based SV/CNV discovery and catalog-based STR genotyping, as well as tumor-only SNV/Indel calling and SV candidate discovery, with results reported in CHM13v2 coordinates.

![Pan4NGS workflow](docs/images/pan4ngs-workflow.svg)

## Choose an analysis

| Analysis | Command options | Guide |
|---|---|---|
| Germline SNV/Indel — DeepVariant | `--variant_type snv_indel` | [User manual](docs/USER_MANUAL.md) |
| Graph-panel SV/CNV genotypes — PanGenie | `--variant_type sv` | [User manual](docs/USER_MANUAL.md) |
| Germline SV discovery — Manta | `--variant_type sv_calling` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Autosomal CNV discovery — CNVnator | `--variant_type cnv` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Catalog-based STR genotyping — ExpansionHunter | `--variant_type str` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| All three discovery/repeat branches | `--variant_type discovery` | [Discovery guide](docs/GERMLINE_DISCOVERY.md) |
| Tumor-only SNV/Indel — Mutect2 | `--analysis_type somatic --variant_type snv_indel` | [Somatic quick start](docs/SOMATIC_QUICK_START.md) |
| Tumor-only SV candidates — Manta | `--analysis_type somatic --variant_type sv` | [Somatic quick start](docs/SOMATIC_QUICK_START.md) |

Read preparation, KMC/KFF counting and CPC2 haplotype sampling are shared across analyses. PanGenie uses the personal GBZ and paired reads directly. All alignment-based branches use Giraffe mapping and graph-to-CHM13 projection, followed by caller-specific BAM preparation. Germline SNV/Indel uses left alignment and ABRA2; tumor-only Mutect2 uses per-chromosome left alignment and GATK MarkDuplicates. SV/CNV/STR discovery and tumor-only Manta retain supplementary/SA and paired-read evidence without left alignment or ABRA2.

PanGenie genotypes alleles represented in the sampled graph panel; Manta and CNVnator provide separate alignment-based discovery outputs. ExpansionHunter estimates repeat lengths at catalogued loci. Tumor-only Manta produces unscored SV candidates. The development branches have engineering checks; real-caller and biological validation are still required. See the [validation record](docs/VALIDATION.md).

## Get started

**Version 0.4.0-dev · development snapshot.** Use a Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17 and Python ≥3.9. Download the CHM13v2-based CPC2 graph from [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). You also need matching reference files, a haplotype index and the configured tools or container images; see the [resource guide](resources/README.md).

### 1. Get the pipeline

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-* bin/run-snv-indel bin/run-sv
```

### 2. Configure your resources and reads

For the DeepVariant/PanGenie quick start with paired-end FASTQ input:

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

Choose one branch per run. Germline is the default; somatic requires `--analysis_type somatic`. These examples use Slurm; replace `-profile slurm` with `-profile local` on a single Linux server.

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

**Germline SV/CNV discovery and STR genotyping**

Copy `examples/resources.discovery.json` to `resources.discovery.json` and configure the required caller resources. To run all three branches:

```bash
nextflow run main.nf \
  --analysis_type germline --variant_type discovery --input_type fastq \
  --input samples.csv --resources resources.discovery.json \
  --outdir results/discovery -work-dir work/discovery \
  -profile slurm -resume
```

Use `sv_calling`, `cnv` or `str` instead of `discovery` for one branch. Manta uses a germline model; CNVnator requires explicit autosomal contigs and bin size; ExpansionHunter requires an independently reviewed CHM13 catalog and its provenance metadata. Follow the [discovery guide](docs/GERMLINE_DISCOVERY.md) before running.

**Tumor-only somatic analysis**

Configure `examples/resources.somatic.json` as `resources.somatic.json`. Prepare `samples.tumor.csv` from `examples/samples.tumor_only.fastq.csv` and `pairs.csv` from `examples/pairs.tumor_only.csv`; leave the `normal` column empty.

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type snv_indel --input_type fastq \
  --input samples.tumor.csv --pairs pairs.csv \
  --resources resources.somatic.json \
  --outdir results/tumor_only_snv_indel -work-dir work/tumor_only_snv_indel \
  -profile slurm -resume
```

Use `--variant_type sv` and separate output/work directories for Manta SV candidates. The current workflow rejects matched-normal assignments. Tool/resource setup and BAM/CRAM examples are in the [somatic guide](docs/SOMATIC_QUICK_START.md).

The default request is **24 CPUs and 160 GB RAM per task**. For Slurm account/partition configuration, BAM/CRAM launch commands and resource adjustments, follow the [user guide](docs/USER_MANUAL.md#4-choose-a-workflow-and-run-it).

### 4. Find your results

Paths below are relative to the selected `--outdir`; replace `<sample>` or `<case>` with your sample-sheet or case-sheet identifier.

| Analysis | Main result |
|---|---|
| DeepVariant germline SNV/Indel | `182.dv_post_process/<sample>.WGS.final.vcf.gz` and `.tbi` |
| PanGenie graph-panel genotypes | `210.pangenie/<sample>_genotyping.vcf` |
| Manta germline SV | `germline/sv_calling/<sample>.sv_calling/results/variants/diploidSV.vcf.gz` and `.tbi` |
| CNVnator autosomal CNV | `germline/cnv/<sample>.cnv/<sample>.cnvnator.calls.txt` and `<sample>.root` |
| ExpansionHunter STR | `germline/str/<sample>.str/<sample>.vcf` and `.json` |
| Mutect2 tumor-only SNV/Indel | `somatic/snv_indel/<case>.somatic/<case>.somatic.final.vcf.gz` and `.tbi` |
| Manta tumor-only SV candidates | `somatic/sv/<case>.manta/results/variants/tumorSV.vcf.gz` and `.tbi` |

Mutect2 also retains the complete native filtered callset and a chromosome-status ledger. Manta tumor-only outputs are unscored candidates. Caller outputs remain separate; Pan4NGS does not merge them into one callset or infer absolute copy number.

PanGenie retains the native graph-panel VCF, which may contain SNVs, indels and SVs. Execution reports are under `<outdir>/pipeline_info/`. Keep `work/` while using `-resume`; published combined FASTQs and chunks are symlinks into work storage.

For troubleshooting and complete usage instructions, see the **[Pan4NGS user guide](docs/USER_MANUAL.md)**.

## Citation

Record the exact development snapshot or Git commit used. The following DOI identifies the archived **0.3.0 germline release**, not the current 0.4.0-dev somatic and germline discovery extensions:

> Pan4NGS contributors. (2026). *Pan4NGS* (version 0.3.0). Zenodo. [https://doi.org/10.5281/zenodo.25198909](https://doi.org/10.5281/zenodo.25198909)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25198909.svg)](https://doi.org/10.5281/zenodo.25198909)

Machine-readable citation information is available in [CITATION.cff](CITATION.cff). The code is distributed under the [MIT license](LICENSE).

## Contact

Correspondence and requests for materials should be addressed to **Prof. Shuhua Xu** ([xushua@fudan.edu.cn](mailto:xushua@fudan.edu.cn)). For technical questions and bug reports, please contact **Dr. Xia Tang** ([tangxia@fudan.edu.cn](mailto:tangxia@fudan.edu.cn)) or **Mr. Yu Chai** ([chaim_cy@163.com](mailto:chaim_cy@163.com)).

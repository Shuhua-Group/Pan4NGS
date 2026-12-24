# Pan4NGS

Pan4NGS is a Nextflow DSL2 workflow for germline and somatic variant analysis of human short-read whole genomes. It uses read k-mers to select haplotypes from the CHM13v2-anchored CPC2 pangenome and builds a personalized graph for each sample.

![Pan4NGS workflow with two germline columns (SV/CNV/STR and SNV/indel) and one tumor-only somatic column (SNV/indel and SV candidates)](docs/images/pan4ngs-workflow.svg)

## Choose an analysis

Start with paired-end FASTQ files (`.fastq.gz`) or paired reads extracted from GRCh38-aligned BAM or CRAM files. Pan4NGS reports variants in CHM13v2 coordinates.

**Germline** is the default. Choose one row per run. The `discovery` option runs Manta, CNVnator and ExpansionHunter on the same evidence BAM and keeps their results separate.

| Goal | Tool | `--variant_type` | Guide |
|---|---|---|---|
| Genotype SV and CNV alleles in the sampled graph panel | PanGenie | `sv` | [Panel genotyping](docs/USER_MANUAL.md#pangenie-genotyping-from-fastq) |
| Discover germline SVs | Manta | `sv_calling` | [SV discovery](docs/GERMLINE_DISCOVERY.md) |
| Detect autosomal CNVs by read depth | CNVnator | `cnv` | [CNV discovery](docs/GERMLINE_DISCOVERY.md) |
| Estimate repeat lengths at catalogued STR loci | ExpansionHunter | `str` | [STR genotyping](docs/GERMLINE_DISCOVERY.md#str-catalog-identity-and-coordinates) |
| Run the three alignment-based SV, CNV and STR analyses | Manta, CNVnator and ExpansionHunter | `discovery` | [Combined run](docs/GERMLINE_DISCOVERY.md#2-run-the-branches) |
| Call germline SNVs and short indels | DeepVariant | `snv_indel` | [Small variants](docs/USER_MANUAL.md#snvindel-calling-from-fastq) |

**Somatic** analysis uses Mutect2 or Manta. Add `--analysis_type somatic --pairs pairs.csv` and follow the [somatic quick start](docs/SOMATIC_QUICK_START.md).

| Goal | Tool | `--variant_type` |
|---|---|---|
| Call somatic SNVs and short indels | Mutect2 | `snv_indel` |
| Identify unscored SV candidates | Manta | `sv` |

PanGenie uses read k-mers to genotype a phased panel derived from the personalized graph. This branch skips read alignment. The other branches use Giraffe to map reads to that graph and `vg surject` to project alignments onto CHM13v2. The [workflow guide](docs/USER_MANUAL.md#workflow-and-additional-settings) explains how the pipeline prepares alignments for each caller.

## Get started

**Pan4NGS 0.3.0**

Use a Linux server or Slurm cluster with Nextflow ≥24.10, Java ≥17 and Python ≥3.9. Download the CHM13v2-based CPC2 graph from [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). You also need matching reference files, a haplotype index and the configured tools or container images. See the [resource guide](resources/README.md).

### 1. Get the pipeline

Clone the repository or download [Pan4NGS 0.3.0 from Zenodo](https://doi.org/10.5281/zenodo.25198909).

```bash
git clone https://github.com/Shuhua-Group/Pan4NGS.git
cd Pan4NGS
chmod +x bin/pan4ngs-* bin/run-snv-indel bin/run-sv
```

### 2. Configure your resources and reads

For a first germline run with DeepVariant or PanGenie, copy the FASTQ examples.

```bash
cp examples/resources.json resources.json
cp examples/samples.fastq.csv samples.csv
```

Edit both files to use your actual absolute paths. In `resources.json`, configure the references, graph, container images, runtime and bind directories. In `samples.csv`, use one row per sample.

```csv
sample,sex,fastq_1,fastq_2,alignment
HG002,auto,/data/reads/HG002.R1.fastq.gz,/data/reads/HG002.R2.fastq.gz,
```

Leave `alignment` empty for FASTQ input. DeepVariant and ExpansionHunter support read-based sex-chromosome routing (`auto`) or a `male` or `female` override. For a first DeepVariant run, check the configuration and record the resource checksums before launching Nextflow.

```bash
python3 -m json.tool resources.json > /dev/null
python3 bin/pan4ngs-preflight --resources resources.json \
  --variant-type snv_indel --output resources.snv_indel.lock.json
```

For PanGenie use `--variant-type sv` and a separate lock file. The [discovery](docs/GERMLINE_DISCOVERY.md) and [somatic](docs/SOMATIC_QUICK_START.md) guides use their own resource templates and preflight commands. Run preflight separately to record or verify hashes. Use hyphens in preflight options (`--variant-type`) and underscores in Nextflow options (`--variant_type`).

See the [user guide](docs/USER_MANUAL.md#2-point-pan4ngs-to-your-references-and-tools) for required reference files and container setup, and the [sample-sheet instructions](docs/USER_MANUAL.md#3-list-your-sample-and-read-files) for multi-lane FASTQ and BAM/CRAM input.

### 3. Run your analysis

Choose one branch per run. Germline is the default. Somatic analysis requires `--analysis_type somatic`. These examples use Slurm. Replace `-profile slurm` with `-profile local` on a single Linux server.

**Germline SNV/Indel calling with DeepVariant**

```bash
nextflow run main.nf \
  --variant_type snv_indel --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/snv_indel \
  -work-dir work/snv_indel -profile slurm -resume
```

**PanGenie graph-panel genotyping**

```bash
nextflow run main.nf \
  --variant_type sv --input_type fastq \
  --input samples.csv --resources resources.json \
  --outdir results/pangenie \
  -work-dir work/pangenie -profile slurm -resume
```

**Germline SV/CNV discovery and STR genotyping**

Start with `examples/resources.discovery.json`. Set the paths in your copy, choose autosomes and a bin size for CNVnator, and provide a reviewed CHM13 repeat catalog and its metadata for ExpansionHunter.

```bash
cp examples/resources.discovery.json resources.discovery.json
# Edit resources.discovery.json before continuing.
python3 bin/pan4ngs-preflight --analysis-type germline --variant-type discovery \
  --resources resources.discovery.json --output resources.discovery.lock.json
```

Run all three branches with your germline sample sheet.

```bash
nextflow run main.nf \
  --analysis_type germline --variant_type discovery --input_type fastq \
  --input samples.csv --resources resources.discovery.json \
  --outdir results/discovery -work-dir work/discovery \
  -profile slurm -resume
```

To run a single caller, use `sv_calling`, `cnv` or `str` in both commands. Use a separate lock file and output directory for each run. [Resource requirements by caller](docs/GERMLINE_DISCOVERY.md#1-configure-the-resources).

**Somatic analysis**

Each tumor sample must occur once in the `tumor` column of `pairs.csv`. Keep the final comma so the `normal` field stays empty.

```bash
cp examples/resources.somatic.json resources.somatic.json
cp examples/samples.somatic.fastq.csv samples.somatic.csv
cp examples/pairs.somatic.csv pairs.csv
# Edit the three files before continuing.
python3 bin/pan4ngs-preflight --analysis-type somatic --variant-type snv_indel \
  --resources resources.somatic.json --output resources.somatic_snv_indel.lock.json
```

Run Mutect2 on each tumor.

```bash
nextflow run main.nf \
  --analysis_type somatic --variant_type snv_indel --input_type fastq \
  --input samples.somatic.csv --pairs pairs.csv \
  --resources resources.somatic.json \
  --outdir results/somatic_snv_indel -work-dir work/somatic_snv_indel \
  -profile slurm -resume
```

For Manta candidates, set `--variant-type sv` in preflight and `--variant_type sv` in Nextflow. Use a separate lock, output directory and work directory. Tool/resource setup and BAM/CRAM examples are in the [somatic guide](docs/SOMATIC_QUICK_START.md).

The default request is **24 CPUs and 160 GB RAM per task**. For Slurm account/partition configuration, BAM/CRAM launch commands and resource adjustments, follow the [user guide](docs/USER_MANUAL.md#4-choose-a-workflow-and-run-it).

### 4. Find your results

Paths below are relative to the selected `--outdir`. Replace `<sample>` or `<case>` with your sample-sheet or case-sheet identifier.

| Analysis | Main result |
|---|---|
| DeepVariant germline SNV/Indel | `182.dv_post_process/<sample>.WGS.final.vcf.gz` and `.tbi` |
| PanGenie graph-panel genotypes | `210.pangenie/<sample>_genotyping.vcf` |
| Manta germline SV | `germline/sv_calling/<sample>.sv_calling/results/variants/diploidSV.vcf.gz` and `.tbi` |
| CNVnator autosomal CNV | `germline/cnv/<sample>.cnv/<sample>.cnvnator.calls.txt` and `<sample>.root` |
| ExpansionHunter STR | `germline/str/<sample>.str/<sample>.vcf` and `.json` |
| Mutect2 somatic SNV/Indel | `somatic/snv_indel/<case>.somatic/<case>.somatic.final.vcf.gz` and `.tbi` |
| Manta somatic SV candidates | `somatic/sv/<case>.manta/results/variants/tumorSV.vcf.gz` and `.tbi` |

Mutect2 retains the full filtered callset and a chromosome status report. Its final VCF includes both `PASS` and unfiltered (`.`) records. Somatic calls may include inherited variants. Manta reports unscored SV candidates.

The PanGenie VCF can also contain SNVs and indels. Check panel membership before combining samples. An allele absent from a sample’s panel was never tested. A panel genotype does not establish absolute copy number.

For reproducibility, save the Zenodo DOI or Git commit, resource lock, input sheets, launch command and reports under `<outdir>/pipeline_info/`. Keep `work/` and the Nextflow cache for `-resume`. Combined FASTQs and chunks link to work storage. See [workflow checks](docs/VALIDATION.md) for test commands and environment requirements.

For troubleshooting and complete usage instructions, see the **[Pan4NGS user guide](docs/USER_MANUAL.md)**.

## Citation

If you use Pan4NGS, please cite the preprint and the software version you used. For runs from GitHub, also report the exact commit.

**Preprint**

> Chai, Y., Tang, X., Yang, Z., Li, S., Zeng, W., Lu, Y., Xu, S. & Chinese Pangenome Consortium (CPC). (2026). [Pan4NGS: A pangenome-guided framework for germline and somatic variant analysis from short-read whole-genome sequencing](https://www.biorxiv.org/content/10.64898/2026.12.21.775863v1). *bioRxiv*, version 1. DOI: 10.64898/2026.12.21.775863

**Software**

> Pan4NGS contributors. (2026). *Pan4NGS: A pangenome-guided framework for germline and somatic variant analysis from short-read whole-genome sequencing* (version 0.3.0). Zenodo. [https://doi.org/10.5281/zenodo.25198909](https://doi.org/10.5281/zenodo.25198909)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25198909.svg)](https://doi.org/10.5281/zenodo.25198909)

Machine-readable citation information is available in [CITATION.cff](CITATION.cff). The code is distributed under the [MIT license](LICENSE).

## Contact

Correspondence and requests for materials should be addressed to **Prof. Shuhua Xu** ([xushua@fudan.edu.cn](mailto:xushua@fudan.edu.cn)). For technical questions and bug reports, please contact **Dr. Xia Tang** ([tangxia@fudan.edu.cn](mailto:tangxia@fudan.edu.cn)) or **Mr. Yu Chai** ([chaim_cy@163.com](mailto:chaim_cy@163.com)).

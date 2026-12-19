# Germline SV/CNV discovery and repeat genotyping

Pan4NGS 0.4.0-dev adds three optional branches alongside the existing DeepVariant and PanGenie workflows. Outputs use **CHM13v2 coordinates**. These are development integrations with engineering tests; real vg/Manta/CNVnator/ExpansionHunter runs and biological benchmarks are still required.

| `--variant_type` | Tool and purpose | Main output relative to `<outdir>` |
|---|---|---|
| `sv` | Existing PanGenie graph-panel genotyping | `210.pangenie/<sample>_genotyping.vcf` |
| `sv_calling` | Manta germline SV discovery | `germline/sv_calling/<sample>.sv_calling/results/variants/diploidSV.vcf.gz` and `.tbi` |
| `cnv` | CNVnator autosomal read-depth CNV discovery | `germline/cnv/<sample>.cnv/<sample>.cnvnator.calls.txt` and `<sample>.root` |
| `str` | ExpansionHunter catalog-based repeat-length genotyping | `germline/str/<sample>.str/<sample>.vcf` and `.json` |
| `discovery` | Run all three new branches on the same evidence BAM | All three outputs above |

The PanGenie output path remains `<outdir>/210.pangenie/`, outside the new `germline/` subdirectory. Each new caller directory includes `provenance.json`. Preserve native FILTER, genotypes, confidence intervals, BND representation and caller-specific fields. The pipeline does not automatically merge these outputs, split multiallelic records, convert CNVnator depth into absolute copy number, or rewrite repeat genotypes as sequence-resolved SV alleles. An empty successful CNV calls table is permitted and is distinct from a failed task.

## 1. Configure the resources

```bash
chmod +x bin/pan4ngs-*
cp examples/resources.discovery.json resources.discovery.json
```

Replace all `/absolute/...` paths. Retain the matched CPC2 GBZ and haplotype index. Supply these additional fields:

| Setting | Requirement |
|---|---|
| `germline_ref` | Exact CHM13 FASTA represented by the graph's projected reference paths, with adjacent `.fai`. Sequence identity requires provenance checks; matching names/lengths alone is insufficient. |
| `germline_reference_build` | `CHM13v2.0` |
| `cnv_bin_size` | Explicit positive integer in bases. The example uses 1,000 bp; choose and validate it for the coverage and desired size range. |
| `cnv_chromosomes` | Nonempty unique subset of projected autosomes. The current branch rejects sex chromosomes and chrM because their dosage baselines are not modeled. |
| `str_catalog` | ExpansionHunter JSON catalog defined and independently checked against this exact CHM13 reference. No catalog is bundled. |
| `str_catalog_metadata` | Catalog provenance JSON; see the example and checks below. Required for `str` and `discovery`. |
| `images.manta`, `images.cnvnator`, `images.expansionhunter` | Local SIF images, or omit entries to use executables on PATH. Supply the installation-specific runtime/dependencies within each image. |

Interfaces were checked against Manta 1.6.0, CNVnator 0.4.1 and ExpansionHunter 5.0.0 upstream documentation/source. This is not a production compatibility certification. Freeze actual versions and image digests before analysis. CNVnator requires its ROOT dependencies and an installation supporting `-fasta`. Manta must provide `configManta.py` and the Python runtime needed by its generated `runWorkflow.py`. ExpansionHunter is intended for PCR-free short-read WGS. Third-party software retains its own licensing terms; Pan4NGS does not redistribute these tools.

The other required interfaces are KMC/KFF, vg `haplotypes`, `index`, `minimizer`, `giraffe`, **`surject --supplementary`**, and samtools. vg supplementary support is checked at runtime. The new evidence path does not change the existing germline DeepVariant preparation.

### STR catalog identity and coordinates

Use `examples/str_catalog.metadata.example.json` as a template. Set:

- `reference_build`: `CHM13v2.0`;
- `source` and `version`: the actual catalog origin and reviewed version;
- `reference_sha256`: SHA256 of the exact uncompressed FASTA at `germline_ref`;
- `catalog_sha256`: SHA256 of the catalog JSON.

Compute hashes with `sha256sum FILE` on Linux. These fingerprints bind files to the declared resource record; they do not prove that a catalog was scientifically constructed correctly. The pipeline additionally checks unique locus IDs, required fields, region/type counts, target projection membership, and reference/off-target interval bounds. ExpansionHunter coordinates are **0-based, half-open**. Review locus structures, repeat motifs, interruptions, flanks and off-target regions against CHM13 sequence. Do not relabel a GRCh38 catalog or assume a coordinate-only liftover is sufficient. The source FASTA must not be edited after catalog approval.

ExpansionHunter estimates repeat lengths at supplied loci; it does **not** discover arbitrary novel TR loci or infer somatic repeat mosaicism. When `sex=auto`, the established chrY/chrX read-count rule is applied to the unprefixed evidence BAM; unresolved sex fails explicitly. Set `male`/`female` in the sample sheet when appropriate, especially if chrX/chrY are absent from the configured projection. The selected label and counts are retained in `<sample>.sex.json`.

Run preflight separately to record resource checksums. Nextflow does not repeat the hash scan at launch.

```bash
bin/pan4ngs-preflight --analysis-type germline --variant-type discovery \
  --resources resources.discovery.json --output resources.discovery.lock.json
```

Choose `sv_calling`, `cnv` or `str` instead when preparing a single branch. Manta alone needs no repeat catalog or CNV settings; CNVnator alone needs no repeat catalog. Configured images for unrelated callers are not required.

## 2. Run the branches

Use the same sample-sheet formats as the [main user manual](USER_MANUAL.md): paired-end FASTQs or BAM/CRAM read sources. A pair sheet is not used for germline analysis.

```bash
nextflow run main.nf \
  --analysis_type germline --variant_type discovery \
  --input_type fastq --input samples.csv \
  --resources resources.discovery.json \
  --process_cpus 24 --process_memory '160 GB' \
  --outdir results/germline_discovery -work-dir work/germline_discovery \
  -profile slurm -resume
```

Replace `discovery` with `sv_calling`, `cnv` or `str` to run only one tool. For BAM/CRAM replace `--input_type fastq` with `bam_cram` and supply alignment sample sheets; CRAM requires its original decoding reference. These alignments supply reads and are remapped to CPC2, rather than lifted over. Use `-profile local` on a single Linux server. CPU and memory requests are per task. Each branch has a separate work directory; retain work storage for `-resume`.

## 3. Evidence preparation and interpretation

Read k-mers (KMC, default k=29) guide `vg haplotypes --include-reference --diploid-sampling`; Giraffe maps reads to the resulting personal graph. The new branches project reads with supplementary alignment support, normalize coordinate names and equivalent CIGAR operations, repair mate metadata, coordinate-sort, and mark duplicates. They retain clipping, discordant-pair and supplementary/SA evidence available from projection. Find each evidence BAM, index, duplicate metrics and projection provenance under `germline/alignments/<sample>/`. Independent libraries are currently treated as one merged library per sample; UMI handling is not implemented.

This path **does not use left alignment or ABRA2**. It shares the SV evidence-preparation implementation with tumor-only Manta, with a separate germline resource configuration and separate output names. It does not run somatic callers or introduce tumor/normal roles. PanGenie remains an independent graph-panel branch.

- **Manta:** a single sample is supplied using `--bam`, with its germline diploid model; native `diploidSV` and other Manta results are preserved. Tumor-only Manta instead receives `--tumorBam` and emits unscored candidates.
- **CNVnator:** a temporary depth BAM excludes unmapped, secondary, supplementary, QC-fail and duplicate records (SAM flags `0xF04`). It runs tree → histogram → statistics → partition → call with the explicit bin size and the exact FASTA. GC correction is retained. The native table reports normalized depth; the ROOT file is retained, and the temporary depth BAM is removed after success. OpenMP threads are bounded by the task CPU request; not every stage uses all threads.
- **ExpansionHunter:** preserves native VCF/JSON repeat-size genotypes and confidence intervals. Catalog targets determine the tested locus space. Long expansions can remain lower bounds or uncertain rather than fully resolved alleles.

Normal diploid graph sampling and graph projection may reduce evidence for alleles absent from the sampled graph. Depth distortion, repeat ambiguity and projection loss require validation; alignment-based discovery does not guarantee recovery of every novel SV. The current CNV branch does not infer tumor purity, ploidy, allele-specific copy number or somatic CNVs. Any future cross-caller integration must retain source calls and reconcile breakpoint, allele, repeat and copy-number semantics explicitly.

## Method sources

The hybrid strategy is informed by [PanVariants](https://doi.org/10.1093/gigascience/giag105), whose Methods combine PanGenie, Manta, CNVnator and ExpansionHunter. Pan4NGS uses CPC2/CHM13 resources and preserves separate native outputs; it does not reproduce that paper's in-house merge rules or inherit its reported accuracy.

- [Manta 1.6.0 user guide](https://github.com/Illumina/manta/blob/v1.6.0/docs/userGuide/README.md)
- [CNVnator 0.4.1 usage](https://github.com/abyzovlab/CNVnator/blob/v0.4.1/README.md)
- [ExpansionHunter 5.0.0 usage](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/03_Usage.md) and [catalog specification](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md)

# Reference and software resources

**CPC2 graph download:** [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii).

Select the graph based on CHM13v2 coordinates and use a matching GBZ/haplotype
index pair. This is the project download page, rather than a pinned individual
asset URL. Approved asset filenames, checksums and production container/tool
versions still need to be recorded for a reproducible run.
`RELEASE_STATUS.json` records the download entry and remaining manifest status.

## Choose a resource template

| Analysis | Template | Required branch-specific resources |
|---|---|---|
| DeepVariant / PanGenie | `examples/resources.json` | DeepVariant additionally needs cleaned CHM13 FASTA and PAR BED |
| DeepVariant / PanGenie with CRAM | `examples/resources.bam_cram.json` | Exact original CRAM decoding FASTA |
| Germline Manta / CNVnator / ExpansionHunter | `examples/resources.discovery.json` | Exact CHM13 FASTA; CNV bin/autosomes for CNVnator; validated CHM13 catalog and metadata for ExpansionHunter |
| Tumor-only Mutect2 / Manta | `examples/resources.somatic.json` | CHM13 somatic FASTA; dictionary for Mutect2; optional matching AF/PoN/contamination VCFs |

Every template requires matching CPC2 GBZ and `.hapl` resources, KMC/KFF and vg haplotype sampling. Alignment-based branches also use Giraffe and caller-specific projection/preparation. PanGenie consumes the personal graph and paired reads directly. When using CRAM with any template, configure the exact original `input_cram_ref` separately from the CHM13 caller reference.

To prepare a run with resources you already have:

1. Edit the paths in `resources.json` using the examples in the repository.
2. Run `python3 bin/pan4ngs-preflight --resources resources.json --variant-type snv_indel --output resources.lock.json`
   (use `--variant-type sv` for PanGenie).
3. Resolve every reported error. The tool records SHA256 and byte size for
   relevant references and images, and checks configured contigs and PAR bounds.
4. Archive the lock and configuration with a tool-version record and a tested
   source commit. Before repeating a run, use the same command with
   `--verify-lock resources.lock.json --output resources.rechecked.json`.

Run preflight separately. The initial scan reads entire assets to calculate hashes. Nextflow checks configured paths at launch and does not automatically recheck a saved lock. A `ready` lock means
those file and interval checks passed; it is not a claim that graph/haplotype
indices, container commands or biological outputs have been validated.

Record these details before a production release:

| Resource | Required record |
|---|---|
| CPC2 GBZ + `.hapl` | Release/accession, construction command/version, sample exclusions, reference paths, matching k-mer parameters, SHA256 |
| CHM13v2 `ref` + `ref_clean` | Source accession, cleaning procedure, FAI/dictionary, contig and sequence compatibility, SHA256 |
| PAR BED | Assembly, interval source, coordinate convention, boundary validation, SHA256 |
| GRCh38 CRAM reference | Exact encoding FASTA identity and FAI, SHA256 |
| SIF images | Source recipe/registry URI, immutable image SHA256/digest, all tool versions |
| Validation dataset | Read identity, independent truth and intervals, exclusions, input/build contract, sample and variant denominators |

Retain the current graph-sampling and panel-filter policy when comparing with a
frozen benchmark. A personalized panel is not the complete CPC2 allele universe.
Do not reuse older accuracy results as validation of this development snapshot.

Third-party tool and resource licenses remain separate from the software MIT
license. This repository does not bundle reference assets, repeat catalogs or tool images.

## Somatic development resources

The current somatic workflow is tumor-only and uses the same sample-derived personal-graph preparation: KMC/KFF, matching CPC2 GBZ + `.hapl`, then Giraffe. The SNV/Indel branch additionally requires FreeBayes `bamleftalign`, GATK 4 MarkDuplicates and bcftools. For `--analysis_type somatic`, use `examples/resources.somatic.json` and the [somatic quick start](../docs/SOMATIC_QUICK_START.md). GATK 4 and Manta are separate tool images; all caller resources use CHM13 coordinates. Add `--analysis-type somatic` to `pan4ngs-preflight` to inventory/hash the somatic FASTA, dictionary, optional VCF/index resources and relevant images. This verifies file identity, not biological accuracy or tool compatibility.

## Germline discovery resources

See the [discovery guide](../docs/GERMLINE_DISCOVERY.md) and `examples/resources.discovery.json` for the exact CHM13 FASTA, explicit CNV bin/contig settings, optional caller images, and a CHM13 repeat catalog with reference/catalog SHA256 provenance. No biological repeat catalog or new production image bundle is distributed.

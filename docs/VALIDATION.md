# Validation status

Pan4NGS remains **0.3.0**, in private development. Use the exact Git commit to
identify corrected snapshots. No production release or biological-validation
claim is implied by the checks below.

## Completed software checks (6 December 2026)

- 21 unit and semantic tests passed, including real HTSlib/bcftools-backed VCF
  concatenation preserving PAR fixture GT, multiallelic GT/PL, phased GT and
  FORMAT values; incomplete/duplicate chromosome inputs are rejected.
- 11 Nextflow integration cases passed: four workflow/input combinations plus
  seven expected input-validation failures. Tasks use `-stub-run`; these checks
  validate scheduling and file routing, not biological tools.
- Tested locally with Nextflow 24.10.6 (build 5937), Eclipse Temurin Java
  17.0.21.1+2, Python 3.10 and pysam 0.23.3 on macOS arm64. Linux CI runs the
  same suite; see the actual GitHub Actions run for its result.
- GitHub Actions are pinned to source commits and the workflow has read-only
  repository permissions. Test dependencies are in `requirements-test.txt`.

## Resource manifest and production validation

The CPC2 graph download entry is available at [CPC Phase II](https://pog.fudan.edu.cn/cpc/#/phaseii). Approved immutable graph/reference/container identities, tested production tool versions and independent whole-genome validation remain to be recorded. See [resource status](../resources/RELEASE_STATUS.json).

The following remain unqualified:

- Real vg/DeepVariant/PanGenie WGS execution on FASTQ and CRAM inputs.
- Graph/reference/haplotype-index compatibility and full-chromosome phasing.
- Accuracy and candidate-space effects of using the sampled CPC2 panel.
- PanGenie chrX/chrY/chrM ploidy interpretation, mitochondrial/heteroplasmy calls,
  and CNV-specific accuracy or absolute copy-number estimation.

The current chromosome configuration is retained for compatibility. QC records
identify the sampled panel and unvalidated ploidy contigs; such a record does
not validate those scientific uses.

## Before publication

1. Release approved references/images and archive an approved resource lock,
   construction provenance, tool versions and reference/contig checks.
2. Run both branches on representative FASTQ/CRAM data, review all sample and
   chromosome outputs and retain logs, QC reports and checksums.
3. Benchmark against independent truth with explicit variant-class/region
   denominators. Distinguish panel-excluded variants from genotyping errors.
4. Reconcile claims with those results, then freeze a publication snapshot and
   its archive identifier. Older benchmark results must not be silently assigned
   to the corrected 0.3.0 code.

# Validation status

**Pan4NGS 0.4.0-dev — engineering validation, 18 December 2026.**

This is a development snapshot. It has no new biological-validation or real-caller performance claim. Identify it by the delivered source manifest/checksums or an eventual Git commit. The archived v0.3.0 DOI does not identify this snapshot.

## Completed checks

- **33 Python unit/semantic tests passed**, including actual HTSlib BAM sorting, mate repair, duplicate marking and indexing; supplementary reads and SA coordinate tags were retained. Real HTSlib/bcftools VCF regression tests preserved PAR, multiallelic, phased and FORMAT values.
- **14 somatic Nextflow integration cases passed**: eight combinations of paired/tumor-only, FASTQ/BAM-CRAM and SNV-Indel/SV; one mixed-design run; and five invalid pair-sheet cases rejected before task submission. These use stub tasks and verify routing, including normal-only sampling and graph sharing.
- **Six non-stub Nextflow process invocations passed with mock executables**, checking BAM/caller input staging, paired/tumor-only arguments, and CPU/memory interpolation. The mock executables do not call variants.
- **11 germline Nextflow regression cases passed**: four workflow/input combinations and seven expected validation failures, using stub tasks.
- Caller-wrapper tests checked Mutect2 versus Manta arguments, optional contamination resources, native-output preservation and failure propagation using mock callers.
- Local environment: macOS arm64, Nextflow 24.10.6, Java 17.0.21.1+2, Python 3.10, pysam 0.23.3. CI configuration includes the new tests; this local work does not assert a successful remote CI run.

## Reproduce engineering tests

```bash
python3 -m pip install -r requirements-test.txt
python3 -m unittest discover -s tests -v
python3 tests/check_input_modes.py --nextflow nextflow --output /tmp/pan4ngs-germline-tests
python3 tests/check_somatic_modes.py --nextflow nextflow --output /tmp/pan4ngs-somatic-tests
python3 tests/check_somatic_commands.py --nextflow nextflow --output /tmp/pan4ngs-somatic-commands
```

Each integration-test output path must be new. Synthetic fixtures are unsuitable for biological analysis. Unit tests report skipped HTSlib checks if pysam is unavailable; install the pinned dependency to run them.

## Remaining production validation

- Exact graph/reference/haplotype compatibility, production tool versions and immutable container/resource identities must be frozen. See [resource status](../resources/RELEASE_STATUS.json).
- Somatic vg/GATK/Manta end-to-end runs, Slurm execution, real CPU hours and peak memory have not been measured in this work.
- Benchmark independent tumor–normal material with explicit VAF, purity, copy-number, variant-class and region strata. Assess effects of graph selection and projection, especially novel SVs. Tumor-only Manta output is unscored candidate evidence, not a confirmed somatic set.
- Existing germline and PanGenie scientific limitations remain: sampled-panel candidate scope, full-chromosome haplotype continuity, sex/mitochondrial ploidy interpretation, and absolute copy-number estimation require appropriate validation.

The somatic module does not establish CNV accuracy, a low-VAF detection limit, clinical validity, precision, recall or F1. Successful scheduling and file processing are engineering evidence only.

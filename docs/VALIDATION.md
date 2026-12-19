# Validation status

**Pan4NGS 0.4.0-dev — engineering validation, 19 December 2026.**

This is a development snapshot. It has no new biological-validation or real-caller performance claim. Identify it by the delivered source manifest/checksums and exact Git commit. The archived v0.3.0 DOI does not identify this snapshot.

## Completed checks

- **44 Python unit/semantic tests passed**, including actual HTSlib BAM sorting, mate repair, duplicate marking and indexing; supplementary reads and SA coordinate tags were retained. Real HTSlib/bcftools VCF regression tests preserved PAR, multiallelic, phased and FORMAT values.
- **12 tumor-only Nextflow integration cases passed**: four FASTQ/BAM-CRAM × SNV-Indel/SV runs; four matched-normal assignments rejected before preparation; and four invalid case sheets rejected before task submission. Stub traces confirm sample-specific KMC/haplotype sampling in both somatic branches and the left-alignment → GATK MarkDuplicates → per-chromosome Mutect2 route.
- **Six non-stub Nextflow process invocations passed with mock executables**, checking BAM/caller input staging, tumor-only arguments, and CPU/memory interpolation. The mock executables do not call variants.
- **11 germline Nextflow regression cases passed**: four workflow/input combinations and seven expected validation failures, using stub tasks.
- Caller-wrapper tests checked Mutect2 versus Manta arguments, optional contamination resources, native-output preservation and failure propagation using mock callers.
- Local environment: macOS arm64, Nextflow 24.10.6, Java 17.0.21.1+2, Python 3.10, pysam 0.23.3. CI configuration includes the new tests; this local work does not assert a successful remote CI run.

- **Eight germline discovery routing cases passed**: FASTQ/BAM-CRAM × Manta/CNVnator/ExpansionHunter/all three, using stub tasks.
- **Eight non-stub discovery process invocations passed with mock executables**: two evidence BAM tasks plus six caller tasks; verifies input-sex interpolation, staged inputs and CPU/memory arguments.
- Discovery tests used actual HTSlib BAMs for BAM-adapter execution, primary depth-read selection and header/sample validation; mock callers checked native-output preservation, Manta germline arguments, CNV GC/bin configuration, zero-call handling, STR inference/overrides, reference/catalog checksums, invalid bounds and failure propagation. These are not real caller runs.

- **13 non-stub production somatic-subworkflow tasks passed with mock executables**, covering shared KMC/HAP/index/map/surject, two independent left-align/MarkDuplicates/Mutect2 chromosome chains and gather. Real HTSlib tests cover coordinate/sample preservation, zero-read accounting, adjacent index naming, native filtered versus final selection and rejection of missing/duplicate chromosome outputs. Left-alignment and GATK caller algorithms are mocked, not biologically validated.

## Reproduce engineering tests

```bash
python3 -m pip install -r requirements-test.txt
python3 -m unittest discover -s tests -v
python3 tests/check_input_modes.py --nextflow nextflow --output /tmp/pan4ngs-germline-tests
python3 tests/check_somatic_modes.py --nextflow nextflow --output /tmp/pan4ngs-somatic-tests
python3 tests/check_somatic_commands.py --nextflow nextflow --output /tmp/pan4ngs-somatic-commands
python3 tests/check_somatic_small_commands.py --nextflow nextflow --output /tmp/pan4ngs-somatic-small-commands
python3 tests/check_discovery_modes.py --nextflow nextflow --output /tmp/pan4ngs-discovery-tests
```

Each integration-test output path must be new. Synthetic fixtures are unsuitable for biological analysis. Unit tests report skipped HTSlib checks if pysam is unavailable; install the pinned dependency to run them.

## Remaining production validation

- Exact graph/reference/haplotype compatibility, production tool versions and immutable container/resource identities must be frozen. See [resource status](../resources/RELEASE_STATUS.json).
- Somatic vg/GATK/Manta end-to-end runs, Slurm execution, real CPU hours and peak memory have not been measured in this work.
- Benchmark independent tumor–normal material with explicit VAF, purity, copy-number, variant-class and region strata. Assess effects of graph selection and projection, especially novel SVs. Tumor-only Manta output is unscored candidate evidence, not a confirmed somatic set.
- Existing germline and PanGenie scientific limitations remain: sampled-panel candidate scope, full-chromosome haplotype continuity, sex/mitochondrial ploidy interpretation, and absolute copy-number estimation require appropriate validation.

The somatic module does not establish CNV accuracy, a low-VAF detection limit, clinical validity, precision, recall or F1. Successful scheduling and file processing are engineering evidence only.

## Germline discovery resource/benchmark gaps

No production CHM13 ExpansionHunter catalog or frozen Manta/CNVnator/ExpansionHunter image set is bundled. Validate all target motifs, flanks, interruptions and off-target definitions against the exact FASTA. File hashes and interval bounds do not certify catalog biology. Validate CNV bin-size sensitivity and graph-projection depth bias independently; the implemented CNV model is autosomal, not tumor absolute-copy-number inference. Discovery callers retain separate native outputs. No PanVariants merge rules, accuracy figures or benchmarks are imported.

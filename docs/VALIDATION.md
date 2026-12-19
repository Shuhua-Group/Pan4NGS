# Validation status

**Pan4NGS 0.4.0-dev — engineering validation, 19 December 2026.**

This is a development snapshot. It has no new biological-validation or real-caller performance claim. Identify it by the delivered source manifest/checksums and exact Git commit. The archived v0.3.0 DOI does not identify this snapshot.

## Completed checks

These checks used Nextflow 24.10.6, Java 17, Python 3.10 and pysam 0.23.3 on macOS. The Python suite passed 50 tests. These include HTSlib-based checks on synthetic BAM and VCF files covering mate repair, duplicate marking, coordinate names, supplementary alignments, phasing and FORMAT fields.

| Nextflow routing tests | Successful routes | Rejected before a task ran |
|---|---:|---:|
| DeepVariant and PanGenie | 5 | 11 |
| Germline SV, CNV and STR workflows | 8 | 0 |
| Tumor-only Mutect2 and Manta | 4 | 11 |

The 39 routing cases used stub tasks. They covered FASTQ and BAM/CRAM input selection, repeated lane basenames, empty or malformed input sheets and unsupported matched-normal designs.

Separate Nextflow tests executed the command templates with mock executables. Two germline runs started at `main.nf` and checked read order, singleton chromosome groups and the alignment-free PanGenie route. Other tests checked male and female DeepVariant commands, evidence BAM inputs, caller arguments, chromosome-specific Mutect2 processing, duplicate metrics and gathering. The mock executables cannot establish caller accuracy or compatibility with production images.

## Reproduce engineering tests

```bash
python3 -m pip install -r requirements-test.txt
python3 -m unittest discover -s tests -v
python3 tests/check_dv_sex.py --nextflow nextflow --output /tmp/pan4ngs-dv-sex-tests
python3 tests/check_germline_commands.py --nextflow nextflow --output /tmp/pan4ngs-germline-commands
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

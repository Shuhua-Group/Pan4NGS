# Workflow checks

**Pan4NGS 0.3.0 — workflow checks on the main branch, 19 December 2026.**

Record the exact Git commit, configuration and resource lock for each run.

## Completed checks

The [tested workflow](https://github.com/Shuhua-Group/Pan4NGS/tree/dc89ae04a6ec4d194ba698a0c4a9dc5ae4106d7c) included the updates to the main branch. These checks used Nextflow 24.10.6, Java 17, Python 3.10 and pysam 0.23.3 on macOS. The Python suite passed 51 tests. These include HTSlib-based checks on synthetic BAM and VCF files covering mate repair, duplicate marking, coordinate names, supplementary alignments, phasing and FORMAT fields.

| Nextflow routing tests | Successful routes | Rejected before a task ran |
|---|---:|---:|
| DeepVariant and PanGenie | 6 | 15 |
| Germline SV, CNV and STR workflows | 8 | 0 |
| Tumor-only Mutect2 and Manta | 4 | 11 |

The 44 routing cases used stub tasks. They covered FASTQ and BAM/CRAM input selection, repeated lane and resource filenames, incorrect parameter names, empty or malformed input sheets and unsupported matched-normal designs.

Separate Nextflow tests executed the command templates with mock executables. Two germline runs started at `main.nf` and checked read order, singleton chromosome groups and the alignment-free PanGenie route. Other tests checked male and female DeepVariant commands, evidence BAM inputs, caller arguments, chromosome-specific Mutect2 processing, duplicate metrics and gathering. These checks exercise command construction and file handling. Test your tool installations separately on a compute node.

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

Choose new output paths for the integration tests. Install the pinned pysam dependency to include the HTSlib checks.

## Check a deployment

1. Confirm that the compute nodes can read the sample files and resources. Check the runtime and executable paths for each selected caller.
2. Run the branch-specific [resource checks](../resources/README.md). Keep a copy of the configuration and the resulting lock.
3. Run a sample from start to finish. Check the trace, sample identifiers, chromosome status, output indexes and caller logs. The [user guide](USER_MANUAL.md#5-find-your-results) lists the output paths.
4. Save the launch command and site configuration with the run reports. Keep the work directory and cache if you plan to resume.

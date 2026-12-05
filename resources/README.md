# Reference and software resources

The CHM13v2-anchored CPC2 graph, matching haplotype index, reference FASTAs,
PAR intervals and production container set are **pending release**. Download
locations, checksums and tested tool versions will be added when those assets
are released. `RELEASE_STATUS.json` records this explicitly.

To prepare a run with resources you already have:

1. Edit the paths in `resources.json` using the examples in the repository.
2. Run `python3 bin/pan4ngs-preflight --resources resources.json --variant-type snv_indel --output resources.lock.json`
   (use `--variant-type sv` for PanGenie).
3. Resolve every reported error. The tool records SHA256 and byte size for
   relevant references and images, and checks configured contigs and PAR bounds.
4. Archive the lock and configuration with a tool-version record and a tested
   source commit. Before repeating a run, use the same command with
   `--verify-lock resources.lock.json --output resources.rechecked.json`.

The initial scan reads entire assets to calculate hashes. A `ready` lock means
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
Do not reuse old accuracy results as validation of the corrected 0.3.0 snapshot.

Third-party tool and resource licenses remain separate from the software MIT
license. This repository does not redistribute the pending reference assets.

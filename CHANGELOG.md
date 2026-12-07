# Change log

## 0.3.0 — 7 December 2026 correction

- Remove the undefined `input_sex` argument from `DV_SEX`; use the upstream
  sex file for sex-chromosome calling. Add a non-stub Nextflow command test.
  The software version remains 0.3.0.

## 0.3.0 — private development corrections, 6 December 2026

The software version remains 0.3.0 at the project owner's request. Identify each
snapshot by its Git commit; earlier 0.3.0 archives remain preserved and are not
interchangeable with this corrected snapshot. Existing benchmark results are
not relabelled as validation of these changes.

- Preserve DeepVariant GT, likelihoods and PAR treatment during final concatenation;
  remove whole-chromosome strict-haploid filtering and regex genotype rewriting.
- Require the complete expected chromosome set and fail on zero-read expected
  chromosomes, duplicate inputs, empty VCFs or unresolved sex routing.
- Honour explicit sample-sheet sex, and write sex-routing and completeness JSON.
- Separate graph sampling from mapping-index construction. PanGenie now consumes
  the personalized graph directly; the SV branch does not run Giraffe.
- Use allocated thread counts for PanGenie; bound GAM copy memory and check KMC
  RAM against allocated memory. Limit resource checks to the selected branch.
- Add semantic VCF regression tests, Nextflow stub integration CI, resource
  preflight/lock tooling, MIT licensing and software citation metadata.
- CPC2 graph download entry: https://pog.fudan.edu.cn/cpc/#/phaseii. Approved
  resource/container identities, a real whole-genome benchmark and a production
  compatibility matrix remain to be recorded.

Pre-correction local snapshot: `a3cbd0b83f691ebdc80c9705cb3d0ed6fedf4157`.
Pre-correction remote snapshot: `1b7eb3d24358a909b0d295e16ea17ad8ec8a7714`.

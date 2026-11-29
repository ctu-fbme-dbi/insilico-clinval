# Changelog

## 1.1.0 (2026-11-29)

The version described in the revised article.

Changed:
- `not_covered` is now reachable. The planting check (`min_alt_reads`, default 1) decides only
  `not_simulated`; `clinval compare --min-covered-alt-reads` (default 3, recorded in the outcome
  parameters) classes a planted variant with fewer true ALT reads as `not_covered`, and only when
  it was not called with the right genotype. In 1.0.0 both used the same threshold, so a shortfall
  was always `not_simulated`. No outcome of the article's runs changes: their only planted variant
  below 3 ALT reads was called correctly.

Added:
- Simulation profiles: optional Mason quality of erroneous bases (`illumina.mismatch_quality_mean_begin`,
  `_mean_end`, `_stddev_begin`, `_stddev_end`). They default to Mason's values, so existing
  profiles keep their configuration hash and give the same Mason arguments and reads;
  `<sample>.simulation.json` now lists the four fields (null when not set).
- Profile `illumina_2x150_30x_t8_errq11` and suite `acmg_sf32_short3_errq11`.
- `scripts/revision_r1/`: analyses added in the revision of the article (fault injection with one
  fault per outcome class, error quality of simulated reads, real HG002 through the tertiary
  analysis with diploid and haploid calling, ClinVar evidence in BIAS-2015 and held-out variants).

## 1.0.0 (2026-11-01)

First public release; the version described in the article.

- Variant selection from ClinGen eRepo and ClinVar, synthetic novel variants, truth VCF with
  expected-outcome metadata on a GIAB HG002 background.
- Read simulation with Mason (seeded, whole genome or regions) and planting check.
- Adapters for nf-core/sarek and BIAS-2015 (Nirvana or VEP), and for black-box commands.
- Comparison with the truth (hap.py/vcfeval and per-finding attribution to the failing stage),
  metrics with Wilson intervals, acceptance criteria and regression diff.
- Fidelity comparison of simulated and real HG002 data.
- Configurations of all test sets and experiments of the article; see `docs/reproducing.md`.

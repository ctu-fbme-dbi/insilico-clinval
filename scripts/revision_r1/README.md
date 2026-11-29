# Analyses of the first revision (R1)

These scripts reproduce the analyses added to the article in answer to the reviewers. Each one reads
the outputs of the article's runs (or the Zenodo data record) and takes every path as an argument.
Run them from the repository root, in the environment where `clinval` is installed.

| Analysis | Article | Scripts | Inputs |
|---|---|---|---|
| Fault injection: one controlled fault per outcome class | Supplementary Note S4, Table S6; Results 3.4 | `inject_faults.py`, `run_fault_injection.sh`, `compare_outcomes.py` | finished run of `acmg_sf32_short1` (Nirvana configuration), pipeline FASTA |
| Error quality of simulated reads (errq11) | Supplementary Note S5, Table S7 | `errq11_compare.py` | runs of `acmg_sf32_short3` and `acmg_sf32_short3_errq11`, their Sarek results |
| Real HG002 through the tertiary analysis, diploid and haploid calling | Supplementary Note S5, Table S8; Discussion | `tertiary_real.py`, `run_tertiary_real.sh`, `reparse_vep.py`, `real_hg002_summary.py`, `chrx_het_calls.py` | DeepVariant VCFs of real HG002 from nf-core/sarek 3.10.0 |
| PS4 from ClinVar submitter counts | Discussion (Reviewer 1, major comment 3) | `bias_rationale.py … ps4` | Zenodo data record |
| Held-out variants in ClinVar | Results 3.3, Discussion (Reviewer 1, minor comment 4) | `heldout_clinvar.py`; proxy: `bias_rationale.py … pp5` | runs of the five test sets, ClinVar VCF of 1 February 2026 |

## Fault injection

The ten faults and their target variants are listed in the docstring of `inject_faults.py`.

Expected result:
- every fault is assigned its class (`not_simulated`, `not_covered`, `mismapped`, `not_called`, `filtered`, `genotype_mismatch`, `not_annotated`, `misclassified`, `report_mismatch`, `false_report`);
- every other planted variant keeps its outcome.

`clinval recheck-planting` exits 4, because F1 removes a planted variant from the reads.

The analysis needs framework version 1.1.0 or later. Version 1.0.0 classed F2 as `not_simulated`, because its planting check and its coverage check used the same threshold.

```bash
scripts/revision_r1/run_fault_injection.sh runs/acmg_sf32_short1 Homo_sapiens_assembly38.fasta \
    configs/runtime/docker-local-build.yaml runs/fault_injection/acmg_sf32_short1
```

## Error quality of simulated reads

`configs/suites/acmg_sf32_short3_errq11.yaml` is `acmg_sf32_short3` with the simulation profile `illumina_2x150_30x_t8_errq11`. That profile sets the mean PHRED quality of erroneous bases to 11 (standard deviation 3), the median quality of erroneous bases in real HG002 reads of the same pipeline. Mason's default is 40 falling to 30. The profile fields `mismatch_quality_*` of `illumina` (documented in `docs/schemas.md`) are new in version 1.1.0. Existing profiles keep their configuration hash, because the new fields default to Mason's values. Simulate, run Sarek and `clinval compare` as for the baseline, then:

```bash
python scripts/revision_r1/errq11_compare.py \
    --baseline runs/acmg_sf32_short3/sut/<pipeline> SAREK_SHORT3/results \
    --errq11 runs/acmg_sf32_short3_errq11/sut/<pipeline> SAREK_ERRQ11/results
```

## Real HG002

The diploid VCF is the default DeepVariant output of nf-core/sarek 3.10.0 for the real HG002 reads used in the fidelity comparison (see the Data Availability Statement of the article).

The haploid VCF comes from the same markduplicates CRAM. It was called with DeepVariant through Sarek (`--step variant_calling --tools deepvariant`), using the process configuration that the framework writes for `configs/adapters/sarek-3.10.0-deepvariant-haploidXY_bias2015-v3.0.0-nirvana.yaml` (`--haploid_contigs=chrX,chrY` and the GRCh38 PAR BED).

```bash
scripts/revision_r1/run_tertiary_real.sh HG002.deepvariant.vcf.gz HG002 \
    configs/runtime/docker-local-build.yaml runs/hg002_real/diploid
scripts/revision_r1/run_tertiary_real.sh HG002.haploidXY.deepvariant.vcf.gz HG002 \
    configs/runtime/docker-local-build.yaml runs/hg002_real/haploid
python scripts/revision_r1/real_hg002_summary.py runs/hg002_real/*/*/sut/*/HG002.findings.json
python scripts/revision_r1/chrx_het_calls.py HG002.deepvariant.vcf.gz
```

`reparse_vep.py` writes the findings of a VEP run whose BIAS-2015 step finished but whose parsing failed with an allele mapper older than release 1.0.0 (VEP alleles trimmed only at the shared suffix). Release 1.0.0 and later contain the fix.

`chrx_het_calls.py` counts heterozygous records before multiallelic records are split (0/1, 0/2 and 1/2). This is the count given in the article: 3,179 for real HG002, 524 of them with an allele fraction below 0.25.

## Evidence from ClinVar in BIAS-2015

```bash
python scripts/revision_r1/bias_rationale.py ZENODO_DIR ps4
python scripts/revision_r1/bias_rationale.py ZENODO_DIR pp5
python scripts/revision_r1/heldout_clinvar.py --runs runs --clinvar clinvar_20260201.vcf.gz \
    --out heldout_clinvar.tsv
```

Results reported in the article:
- Without PP5/BP6, 72 of 87 reported P/LP variants (Nirvana) and 71 of 86 (VEP) received PS4 from ClinVar submitter counts.
- All 65 held-out variants are in ClinVar, and 43 have an expert-panel record (25 of 36 P/LP, 11 of 19 B/LB, 7 of 10 VUS).

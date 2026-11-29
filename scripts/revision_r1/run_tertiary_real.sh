#!/usr/bin/env bash
# BIAS-2015 in the four configurations of the article on a real VCF (revision R1, Note S5).
# Run from the repository root:
#   scripts/revision_r1/run_tertiary_real.sh <VCF> <sample> <runtime yaml> <out dir>
# Example: the default (diploid) and the haploid-XY DeepVariant VCF of real HG002, each to its own
# out dir. Then summarize with real_hg002_summary.py.
set -uo pipefail
VCF=$1; SAMPLE=$2; RT=$3; OUT=$4
for c in nirvana nirvana_noPP5BP6 vep vep_noPP5BP6; do
  echo "=== $c start $(date -Is)"
  python scripts/revision_r1/tertiary_real.py \
    --pipeline "configs/adapters/sarek-3.10.0-deepvariant_bias2015-v3.0.0-$c.yaml" \
    --runtime "$RT" --vcf "$VCF" --sample "$SAMPLE" --out "$OUT/$c"
  echo "=== $c exit $? $(date -Is)"
done

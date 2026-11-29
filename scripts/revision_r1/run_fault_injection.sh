#!/usr/bin/env bash
# Fault injection into the short1 test set (revision R1, Supplementary Note S4).
# Run from the repository root with clinval >= 1.1.0 installed.
#   scripts/revision_r1/run_fault_injection.sh <finished short1 run> <pipeline FASTA> <runtime yaml> <out dir>
# recheck-planting exits 4 by design (F1 removes a planted variant from the reads).
set -uo pipefail
BASE=$1; REF=$2; RT=$3; OUT=$4
SUITE=configs/suites/acmg_sf32_short1.yaml
PIPE=sarek-3.10.0-deepvariant_bias2015-v3.0.0-nirvana
python scripts/revision_r1/inject_faults.py --base-run "$BASE" --pipeline "$PIPE" --reference "$REF" \
  --out "$OUT" || exit 1
clinval recheck-planting --suite "$SUITE" --out "$OUT" --sample positive
echo "recheck-planting exit $? (4 expected)"
clinval compare --suite "$SUITE" --out "$OUT" --pipeline "configs/adapters/$PIPE.yaml" --runtime "$RT" \
  --sample positive --pipeline-reference "$REF"
python scripts/revision_r1/compare_outcomes.py "$BASE/sut/$PIPE/compare/outcomes.tsv" \
  "$OUT/sut/$PIPE/compare/outcomes.tsv" --sample positive

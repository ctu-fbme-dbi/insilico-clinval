"""Heterozygous PASS calls on non-PAR chromosome X of a male sample (revision R1, Note S5).

Counts per VCF record, before multiallelic records are split: a record is heterozygous when its
genotype has two different alleles (0/1, 0/2, 1/2). Low allele fraction uses the first VAF value
of the record. These are the definitions of the manuscript (real HG002: 3,179 heterozygous
calls, 524 with VAF < 0.25).

    python scripts/revision_r1/chrx_het_calls.py HG002.deepvariant.vcf.gz [--max-vaf 0.25]
"""

from __future__ import annotations

import argparse
from collections import Counter

import pysam

# GRCh38 pseudoautosomal regions of chromosome X (1-based, inclusive)
PAR = ((10_001, 2_781_479), (155_701_383, 156_030_895))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("vcf")
    ap.add_argument("--contig", default="chrX")
    ap.add_argument("--max-vaf", type=float, default=0.25)
    a = ap.parse_args()
    gts: Counter[str] = Counter()
    het = low = 0
    with pysam.VariantFile(a.vcf) as vcf:
        for rec in vcf.fetch(a.contig):
            if any(lo <= rec.pos <= hi for lo, hi in PAR) or "PASS" not in rec.filter:
                continue
            s = rec.samples[0]
            gt = s.get("GT")
            if gt is None or None in gt:
                continue
            gts["/".join(str(g) for g in gt)] += 1
            if len(set(gt)) < 2:
                continue
            het += 1
            vaf = s.get("VAF")
            v = vaf[0] if isinstance(vaf, tuple) else vaf
            low += v is not None and float(v) < a.max_vaf
    print("genotypes:", dict(sorted(gts.items())))
    print(f"heterozygous records: {het}; with VAF < {a.max_vaf}: {low}")


if __name__ == "__main__":
    main()

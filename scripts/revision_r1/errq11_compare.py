"""Compare the short3 baseline with its rerun at Mason error quality ~Q11 (revision R1, Note S5).

Both runs have the same truth; the rerun uses the suite ``acmg_sf32_short3_errq11`` (simulation
profile ``illumina_2x150_30x_t8_errq11``). Prints the outcome classes, every planted variant or
false report whose outcome differs, hap.py TP/FP/FN by variant type (all and non-PAR chrX), and the
DeepVariant PASS heterozygous calls on non-PAR chrX (Supplementary Table S7).

    python scripts/revision_r1/errq11_compare.py \\
        --baseline runs/acmg_sf32_short3/sut/<pipeline> SAREK_BASELINE/results \\
        --errq11 runs/acmg_sf32_short3_errq11/sut/<pipeline> SAREK_ERRQ11/results
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import pysam

PAR = ((10_001, 2_781_479), (155_701_383, 156_030_895))
SAMPLES = ("positive", "negative")
Key = tuple[str, str]
Outcome = tuple[str, ...]


def nonpar_x(chrom: str, pos: int) -> bool:
    return chrom == "chrX" and not any(lo <= pos <= hi for lo, hi in PAR)


def outcomes(sut: Path) -> dict[Key, Outcome]:
    with (sut / "compare" / "outcomes.tsv").open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {
        (r["sample_id"], r["variant_id"] or f"FR:{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}"): (
            r["outcome_class"],
            r["stage"],
            r["observed_classification"],
            r["observed_reported"],
            r["call"],
        )
        for r in rows
    }


def happy_counts(sut: Path, sample: str) -> Counter[tuple[str, str, str]]:
    c: Counter[tuple[str, str, str]] = Counter()
    with pysam.VariantFile(str(sut / "compare" / f"{sample}.happy" / f"{sample}.vcf.gz")) as vcf:
        for rec in vcf:
            for smp in ("TRUTH", "QUERY"):
                bd, bvt = rec.samples[smp].get("BD"), rec.samples[smp].get("BVT")
                if bd in ("TP", "FP", "FN"):
                    c[("all", str(bvt), str(bd))] += 1
                    if nonpar_x(rec.chrom, rec.pos):
                        c[("chrX non-PAR", str(bvt), str(bd))] += 1
    return c


def het_x(sarek: Path, sample: str) -> int:
    n = 0
    vcf_path = sarek / "variant_calling" / "deepvariant" / sample / f"{sample}.deepvariant.vcf.gz"
    with pysam.VariantFile(str(vcf_path)) as vcf:
        for rec in vcf.fetch("chrX"):
            if not nonpar_x(rec.chrom, rec.pos) or "PASS" not in rec.filter:
                continue
            gt = rec.samples[0].get("GT")
            n += gt is not None and None not in gt and len(set(gt)) > 1
    return n


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--baseline", nargs=2, type=Path, required=True, metavar=("SUT", "SAREK"))
    ap.add_argument("--errq11", nargs=2, type=Path, required=True, metavar=("SUT", "SAREK"))
    a = ap.parse_args()
    runs = {"baseline": a.baseline, "errq11": a.errq11}
    oc = {name: outcomes(sut) for name, (sut, _) in runs.items()}
    print("== outcome classes")
    for name, o in oc.items():
        print(name, dict(sorted(Counter((k[0], v[0]) for k, v in o.items()).items())))
    print("== differing outcomes (class, stage, observed class, reported, call)")
    keys = sorted(set(oc["baseline"]) | set(oc["errq11"]))
    for k in keys:
        b, e = oc["baseline"].get(k), oc["errq11"].get(k)
        if b != e:
            print(k, "\n   baseline:", b, "\n   errq11:  ", e)
    for smp in SAMPLES:
        hb, he = happy_counts(runs["baseline"][0], smp), happy_counts(runs["errq11"][0], smp)
        print(f"== hap.py counts, {smp} (scope, type, decision): baseline -> errq11")
        for key in sorted(set(hb) | set(he)):
            print("  ", key, hb[key], "->", he[key])
        print(
            f"== PASS heterozygous calls on non-PAR chrX, {smp}:",
            het_x(runs["baseline"][1], smp),
            "->",
            het_x(runs["errq11"][1], smp),
        )


if __name__ == "__main__":
    main()

"""ClinVar review status of the held-out variants (revision R1, Reviewer 1 minor comment 4).

For every planted variant flagged as held out (absent from the eRepo v2.2.0 benchmark of
BIAS-2015), looks up the allele in the ClinVar release read by the annotators and reports whether
ClinVar held an expert-panel (or practice-guideline) record and whether its class agrees with the
eRepo class. Counts planted variants, so a variant planted in two test sets counts twice.
Variants whose held-out flag disagrees with their approval date have status "unknown".

    python scripts/revision_r1/heldout_clinvar.py --runs runs --clinvar clinvar_20260201.vcf.gz \\
        --out heldout_clinvar.tsv
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import pysam

SETS = (
    "acmg_sf32_short1",
    "acmg_sf32_short2",
    "acmg_sf32_short3",
    "acmg_sf32_full1",
    "acmg_sf32_full2",
)
TIER = {
    "pathogenic": "P/LP",
    "likely_pathogenic": "P/LP",
    "benign": "B/LB",
    "likely_benign": "B/LB",
    "uncertain_significance": "VUS",
}


def clinvar_tier(sig: str) -> str:
    s = sig.lower()
    if "conflicting" in s:
        return "conflicting"
    if "pathogenic" in s and "benign" not in s:
        return "P/LP"
    if "benign" in s and "pathogenic" not in s:
        return "B/LB"
    return "VUS" if "uncertain" in s else "other"


def info_str(value: object) -> str:
    if isinstance(value, tuple):
        return ",".join(str(v) for v in value)
    return "" if value is None else str(value)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", type=Path, required=True, help="directory holding the five test sets")
    ap.add_argument("--clinvar", required=True, help="ClinVar VCF (contigs without 'chr')")
    ap.add_argument("--out", type=Path, required=True, help="per-variant TSV")
    a = ap.parse_args()
    cnt: Counter[tuple[str, str, str]] = Counter()
    rows: list[list[str]] = []
    with pysam.VariantFile(a.clinvar) as cv:
        for s in SETS:
            with (a.runs / s / "held_out.tsv").open(newline="") as fh:
                ho = {r["variant_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            with (a.runs / s / "variants.selected.tsv").open(newline="") as fh:
                selected = list(csv.DictReader(fh, delimiter="\t"))
            for v in selected:
                h = ho.get(v["variant_id"])
                if h is None or h["held_out"] != "true":
                    continue
                status = "held_out" if h["agrees_with_date"] == "true" else "unknown"
                tier = TIER[v["erepo_classification"]]
                pos = int(v["pos"])
                hit = [
                    r
                    for r in cv.fetch(v["chrom"].removeprefix("chr"), pos - 1, pos)
                    if r.pos == pos and r.ref == v["ref"] and r.alts == (v["alt"],)
                ]
                rev = sig = ""
                if not hit:
                    key = "not_in_clinvar"
                else:
                    rev = info_str(hit[0].info.get("CLNREVSTAT"))
                    sig = info_str(hit[0].info.get("CLNSIG"))
                    expert = "expert_panel" in rev or "practice_guideline" in rev
                    agree = clinvar_tier(sig) == tier
                    key = ("expert_panel" if expert else "other_status") + (
                        "/same_tier" if agree else f"/{clinvar_tier(sig)}"
                    )
                cnt[(status, tier, key)] += 1
                rows.append([s, v["variant_id"], v["gene"], status, tier, rev, sig])
    for k in sorted(cnt):
        print(*k, cnt[k], sep="\t")
    print("planted held-out or unknown variants:", len(rows))
    with a.out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["set", "variant_id", "gene", "status", "erepo_tier", "CLNREVSTAT", "CLNSIG"])
        w.writerows(rows)


if __name__ == "__main__":
    main()

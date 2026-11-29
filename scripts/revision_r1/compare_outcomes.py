"""Outcome of every planted variant and false report in two ``outcomes.tsv`` files, side by side.

Used for the fault injection (Note S4): each injected variant must change to its expected class,
every other row must stay the same.

    python scripts/revision_r1/compare_outcomes.py BASE/outcomes.tsv FAULTS/outcomes.tsv \\
        --sample positive
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

Row = tuple[str, str, str]


def load(path: Path, sample: str) -> dict[str, Row]:
    out: dict[str, Row] = {}
    with path.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample_id"] != sample:
                continue
            key = r["variant_id"] or f"FR:{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}"
            out[key] = (r["outcome_class"], r["stage"], r.get("call", ""))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("base", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--sample", default="positive")
    a = ap.parse_args()
    b, n = load(a.base, a.sample), load(a.new, a.sample)
    changed = 0
    for k in sorted(set(b) | set(n)):
        rb, rn = b.get(k), n.get(k)
        changed += rb != rn
        print("CHANGED" if rb != rn else "same   ", k, rb, "->", rn)
    print(f"{changed} of {len(set(b) | set(n))} rows changed")


if __name__ == "__main__":
    main()

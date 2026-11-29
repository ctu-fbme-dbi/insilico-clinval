"""Reported findings and chrX classes of tertiary runs on a real genome (revision R1, Note S5).

Takes the ``<sample>.findings.json`` files written by ``tertiary_real.py`` (one per configuration
and calling mode) and prints, per file: the number of findings, the reported findings, and the
classes of the findings on chromosome X (Supplementary Table S8).

    python scripts/revision_r1/real_hg002_summary.py runs/hg002_real/*/*/sut/*/HG002.findings.json
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("findings", type=Path, nargs="+")
    ap.add_argument("--contig", default="chrX")
    a = ap.parse_args()
    for p in a.findings:
        d = json.loads(p.read_text())
        rep = [f for f in d["findings"] if f["reported"]]
        on_x = Counter(f["classification"] for f in d["findings"] if f["chrom"] == a.contig)
        print(
            f"== {p}: {len(d['findings'])} findings, {len(rep)} reported, "
            f"{sum(f['chrom'] == a.contig for f in rep)} reported on {a.contig}"
        )
        for f in rep:
            print(
                "  ",
                f["chrom"],
                f["pos"],
                f["ref"],
                f["alt"],
                f["gene"],
                f["classification"],
                ",".join(f["acmg_criteria"]),
            )
        print(f"   {a.contig} classes:", dict(sorted(on_x.items())))


if __name__ == "__main__":
    main()

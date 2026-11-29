"""ClinVar-based evidence in BIAS-2015 rationales of the five test sets (revision R1).

Reads the Zenodo data record of the article (``results/``, ``interpretation/``, ``test_sets/``)
and prints, per tertiary configuration:

- ``ps4``: planted P/LP variants expected to be reported and reported, and how many of them
  received PS4 from ClinVar submitter counts, PS1 or PM5 (Reviewer 1, major comment 3);
- ``pp5``: per held-out status and expected group, whether PP5/BP6 was applied and whether its
  ClinVar record had expert-panel status (Reviewer 1, minor comment 4; a proxy, see
  ``heldout_clinvar.py`` for the direct lookup).

    python scripts/revision_r1/bias_rationale.py ZENODO_DIR ps4
    python scripts/revision_r1/bias_rationale.py ZENODO_DIR pp5
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

SETS = (
    "acmg_sf32_short1",
    "acmg_sf32_short2",
    "acmg_sf32_short3",
    "acmg_sf32_full1",
    "acmg_sf32_full2",
)
PIPE = "sarek-3.10.0-deepvariant_bias2015-v3.0.0-"
CONFIGS = ("nirvana", "nirvana_noPP5BP6", "vep", "vep_noPP5BP6")
Rationale = dict[str, Any]
Key = tuple[str, str, str, str, str]


def rationales(z: Path, s: str, cfg: str) -> dict[Key, Rationale]:
    out: dict[Key, Rationale] = {}
    for f in sorted((z / "interpretation" / s / f"{PIPE}{cfg}").glob("*.bias_2015.extract.tsv.gz")):
        sample = f.name.split(".")[0]
        with gzip.open(f, "rt", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = (sample, r["chromosome"], r["position"], r["refAllele"], r["altAllele"])
                out[key] = json.loads(r["rationale"])
    return out


def outcome_rows(z: Path, s: str, cfg: str) -> list[dict[str, str]]:
    with (z / "results" / s / f"{PIPE}{cfg}" / "compare" / "outcomes.tsv").open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def strength(c: Rationale, group: str, code: str) -> int:
    return int(c.get(group, {}).get(code, [0])[0])


def ps4(z: Path) -> None:
    for cfg in CONFIGS:
        rep = n_ps4 = n_ps1 = n_pm5 = n_any = 0
        for s in SETS:
            crit = rationales(z, s, cfg)
            for r in outcome_rows(z, s, cfg):
                if not (
                    r["expected_reportable"] == "true"
                    and r["observed_reported"] == "true"
                    and r["expected_classification"] in ("pathogenic", "likely_pathogenic")
                ):
                    continue
                rep += 1
                c = crit.get((r["sample_id"], r["chrom"], r["pos"], r["ref"], r["alt"]))
                if c is None:
                    continue
                a = strength(c, "ps", "ps4") > 0 and "ClinVar submitters" in c["ps"]["ps4"][1]
                b, d = strength(c, "ps", "ps1") > 0, strength(c, "pm", "pm5") > 0
                n_ps4, n_ps1, n_pm5, n_any = n_ps4 + a, n_ps1 + b, n_pm5 + d, n_any + (a or b or d)
        print(
            cfg,
            "reported P/LP",
            rep,
            "PS4 (ClinVar submitters)",
            n_ps4,
            "PS1",
            n_ps1,
            "PM5",
            n_pm5,
            "any",
            n_any,
        )


def pp5(z: Path) -> None:
    for cfg in ("nirvana", "vep"):
        cnt: Counter[tuple[str, str, str]] = Counter()
        for s in SETS:
            with (z / "test_sets" / s / "held_out.tsv").open(newline="") as fh:
                ho = {
                    r["variant_id"]: (
                        "unknown"
                        if r["agrees_with_date"] == "false" and r["held_out"] == "true"
                        else r["held_out"]
                    )
                    for r in csv.DictReader(fh, delimiter="\t")
                }
            crit = rationales(z, s, cfg)
            for r in outcome_rows(z, s, cfg):
                if not r["variant_id"]:
                    continue
                e = r["expected_classification"]
                grp = (
                    "P/LP"
                    if e in ("pathogenic", "likely_pathogenic")
                    else "B/LB"
                    if e in ("benign", "likely_benign")
                    else "VUS"
                )
                c = crit.get((r["sample_id"], r["chrom"], r["pos"], r["ref"], r["alt"]))
                tag = "no_finding"
                if c is not None:
                    p, b = strength(c, "pp", "pp5"), strength(c, "bp", "bp6")
                    text = c["pp"]["pp5"][1] if p else c["bp"]["bp6"][1] if b else ""
                    if not text:
                        tag = "no PP5/BP6"
                    else:
                        m = re.search(r"review status of (.+?)\.", text)
                        status = m.group(1) if m else "?"
                        expert = "expert panel" in status or "practice guideline" in status
                        tag = (
                            f"{'PP5' if p else 'BP6'} strength {p or b} "
                            f"{'expert panel' if expert else 'other status'}"
                        )
                cnt[(ho.get(r["variant_id"], "?"), grp, tag)] += 1
        print("==", cfg)
        for k in sorted(cnt):
            print(*k, cnt[k], sep="\t")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("zenodo_dir", type=Path, help="extracted Zenodo data record")
    ap.add_argument("what", choices=("ps4", "pp5"))
    a = ap.parse_args()
    (ps4 if a.what == "ps4" else pp5)(a.zenodo_dir)


if __name__ == "__main__":
    main()

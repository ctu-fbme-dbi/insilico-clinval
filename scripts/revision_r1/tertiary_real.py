"""Run the tertiary adapter of a pipeline on an existing VCF (revision R1, Note S5: real HG002).

Uses ``insilico_clinval.adapters.run.run_tertiary`` unchanged, with a secondary result that
points at the given VCF. Writes ``<out>/sut/<pipeline>/<sample>.findings.json`` and the
``tertiary/`` working directory.

    python scripts/revision_r1/tertiary_real.py \\
        --pipeline configs/adapters/sarek-3.10.0-deepvariant_bias2015-v3.0.0-nirvana.yaml \\
        --runtime configs/runtime/docker-local-build.yaml --vcf HG002.deepvariant.vcf.gz \\
        --sample HG002 --out runs/hg002_real/diploid/nirvana
"""

from __future__ import annotations

import argparse
from pathlib import Path

from insilico_clinval._runner import Toolbox, load_runtime
from insilico_clinval.adapters import load_pipeline
from insilico_clinval.adapters.run import run_tertiary
from insilico_clinval.schemas.finding import SecondaryResult


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pipeline", type=Path, required=True)
    ap.add_argument("--runtime", type=Path, required=True)
    ap.add_argument("--vcf", type=Path, required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--caller-version", default="1.10.0", help="DeepVariant version of the VCF")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    pipe = load_pipeline(a.pipeline)
    a.out.mkdir(parents=True, exist_ok=True)
    sec = SecondaryResult(
        schema_version=1,
        sample_id=a.sample,
        pipeline=pipe.config.name,
        adapter="external",
        tool="DeepVariant",
        tool_version=a.caller_version,
        alignment=None,
        raw_vcf=str(a.vcf.resolve()),
        filtered_vcf=None,
    )
    res = run_tertiary(
        pipe,
        [sec],
        run_dir=a.out.resolve(),
        fasta=Path("/dev/null"),
        toolbox=Toolbox(load_runtime(a.runtime)),
        manifest=None,
    )
    for fs, path in res:
        print(path, "findings", len(fs.findings), "reported", sum(f.reported for f in fs.findings))


if __name__ == "__main__":
    main()

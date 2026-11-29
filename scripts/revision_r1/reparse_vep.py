"""Re-parse a finished BIAS-2015 VEP output into ``<sample>.findings.json`` (revision R1).

For a tertiary run whose BIAS-2015 step finished but whose parsing failed with an older allele
mapper (VEP alleles trimmed only at the shared suffix, fixed in commit e761251). Writes the
findings exactly as ``run_tertiary`` does; BIAS-2015 is not run again.

    python scripts/revision_r1/reparse_vep.py \\
        --pipeline configs/adapters/sarek-3.10.0-deepvariant_bias2015-v3.0.0-vep.yaml \\
        --out runs/hg002_real/diploid/vep --sample HG002
"""

from __future__ import annotations

import argparse
from pathlib import Path

from insilico_clinval.adapters import load_pipeline
from insilico_clinval.adapters.parsers import parse_bias_tsv, vep_allele_map
from insilico_clinval.adapters.run import sut_dir
from insilico_clinval.jsonio import write_json
from insilico_clinval.schemas import SCHEMA_VERSION
from insilico_clinval.schemas.finding import FindingSet


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pipeline", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="run directory of the tertiary run")
    ap.add_argument("--sample", required=True)
    a = ap.parse_args()
    pipe = load_pipeline(a.pipeline)
    cfg = pipe.config.tertiary
    if cfg.bias2015 is None or cfg.bias2015.annotator != "vep":
        raise SystemExit("the pipeline is not BIAS-2015 with VEP")
    run_dir = a.out.resolve()
    out = sut_dir(run_dir, pipe)
    wd = out / "tertiary" / a.sample
    vcf = wd / "tertiary_input.vcf.gz"
    findings = parse_bias_tsv(
        wd / f"{a.sample}.bias_2015.tsv",
        sample_id=a.sample,
        tool="BIAS-2015",
        tool_version=cfg.bias2015.version,
        report_classifications=cfg.report_classifications,
        allele_map=vep_allele_map(vcf),
    )
    fs = FindingSet(
        schema_version=SCHEMA_VERSION,
        sample_id=a.sample,
        pipeline=pipe.config.name,
        adapter=cfg.adapter,
        tool="BIAS-2015",
        tool_version=cfg.bias2015.version,
        input_vcf=str(vcf.relative_to(run_dir)),
        findings=sorted(findings, key=lambda f: (f.chrom, f.pos, f.ref, f.alt)),
    )
    path = write_json(out / f"{a.sample}.findings.json", fs)
    print(path, "findings", len(fs.findings), "reported", sum(f.reported for f in fs.findings))


if __name__ == "__main__":
    main()

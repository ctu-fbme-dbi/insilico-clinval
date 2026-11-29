"""Inject one controlled fault per outcome class into a finished run (revision R1, Note S4).

Builds a new run directory whose inputs link to the finished run, except for the files that carry
a fault. The faults (Supplementary Table S6) target planted variants of the short1 test set
(positive sample) and one benign background finding:

    F1  not_simulated      true BAM: every read carrying the ALT allele removed
    F2  not_covered        true BAM and alignment: ALT reads thinned to 2; call removed
    F3  mismapped          alignment: ALT reads removed; call removed
    F4  not_called         VCF: record removed
    F5  filtered           VCF: FILTER set to RefCall
    F6  genotype_mismatch  VCF: GT 0/1 changed to 1/1
    F7  not_annotated      findings: finding removed
    F8  misclassified      findings: class set to VUS, not reported
    F9  report_mismatch    findings: class kept, not reported
    F10 false_report       findings: first benign finding on chr19:20-30 Mb set to P and reported

BAM and CRAM are restricted to +-3 kb around each planted variant (the only regions the planting
check and the alignment evidence read); the VCF is complete, so hap.py is unaffected elsewhere.
Then run ``clinval recheck-planting`` (exits 4 because of F1) and ``clinval compare`` on the new
directory; see ``run_fault_injection.sh``. Needs framework version 1.1.0 or later (separate
``--min-covered-alt-reads``), otherwise F2 is classed as not_simulated.

    python scripts/revision_r1/inject_faults.py --base-run runs/acmg_sf32_short1 \\
        --pipeline sarek-3.10.0-deepvariant_bias2015-v3.0.0-nirvana \\
        --reference Homo_sapiens_assembly38.fasta --out runs/fault_injection/acmg_sf32_short1
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path
from typing import Any

import pysam

Allele = tuple[str, int, str, str]
F1: Allele = ("chr17", 43057127, "A", "C")
F2: Allele = ("chr17", 43063951, "T", "A")
F3: Allele = ("chr17", 7670669, "G", "T")
F4: Allele = ("chr17", 7674252, "C", "T")
F5: Allele = ("chr17", 7675989, "C", "T")
F6: Allele = ("chr19", 11089550, "T", "C")
F7: Allele = ("chr19", 11100349, "A", "T")
F8: Allele = ("chr19", 11102741, "G", "A")
F9: Allele = ("chr19", 11105258, "G", "T")
F2_KEEP = 2  # ALT reads kept for F2
PAD = 3000


def alt_read(read: pysam.AlignedSegment, chrom: str, pos: int, alt: str) -> bool:
    if read.reference_name != chrom or read.query_sequence is None:
        return False
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos - 1:
            return bool(read.query_sequence[qpos] == alt)
    return False


def subset(
    src: str,
    dst: Path,
    planted: list[tuple[str, int]],
    drop: list[Allele],
    thin: Allele,
    mode_in: str,
    ref: str | None = None,
) -> int:
    """Copy reads near planted variants; drop ALT reads of `drop`, keep F2_KEEP of `thin`."""
    kw: dict[str, Any] = {"reference_filename": ref} if ref else {}
    seen: set[tuple[str | None, int, int]] = set()
    kept = dropped = 0
    with (
        pysam.AlignmentFile(src, mode_in, **kw) as inp,
        pysam.AlignmentFile(str(dst), "wb", template=inp) as out,
    ):
        for chrom, pos in sorted(set(planted)):
            for r in inp.fetch(chrom, max(0, pos - PAD), pos + PAD):
                key = (r.query_name, r.flag, r.reference_start)
                if key in seen:
                    continue
                seen.add(key)
                if any(alt_read(r, d[0], d[1], d[3]) for d in drop):
                    dropped += 1
                    continue
                if alt_read(r, thin[0], thin[1], thin[3]):
                    if kept >= F2_KEEP:
                        dropped += 1
                        continue
                    kept += 1
                out.write(r)
    tmp = f"{dst}.sorted"
    pysam.sort("-o", tmp, str(dst))
    os.replace(tmp, dst)
    pysam.index(str(dst))
    return dropped


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base-run", type=Path, required=True, help="finished run directory")
    ap.add_argument("--pipeline", required=True, help="pipeline name (directory under sut/)")
    ap.add_argument("--reference", required=True, help="FASTA of the pipeline (to read the CRAM)")
    ap.add_argument("--sample", default="positive")
    ap.add_argument("--out", type=Path, required=True, help="new run directory (must not exist)")
    a = ap.parse_args()
    base, out, s = a.base_run, a.out, a.sample

    out.mkdir(parents=True, exist_ok=False)
    skip = {"sut", "run_manifest.json", ".nextflow", ".nextflow.log", "clinval.log"}
    for p in sorted(base.iterdir()):
        if p.name in skip or p.name.startswith((f"{s}.true.bam", f"{s}.planting_check")):
            continue
        if p.suffix in (".json", ".tsv", ".md"):  # read and re-resolved by clinval: copy
            shutil.copy(p, out / p.name)
        else:
            os.symlink(p.resolve(), out / p.name)
    shutil.copy(base / "run_manifest.json", out / "run_manifest.json")
    sut = out / "sut" / a.pipeline
    sut.mkdir(parents=True)
    other = "negative" if s == "positive" else "positive"
    for f in (f"{other}.secondary.json", f"{other}.findings.json"):
        os.symlink((base / "sut" / a.pipeline / f).resolve(), sut / f)
    sec = json.loads((base / "sut" / a.pipeline / f"{s}.secondary.json").read_text())
    planting = json.loads((base / f"{s}.planting_check.json").read_text())
    planted = [(v["chrom"], int(v["pos"])) for v in planting["variants"]]
    inject = out / "inject"
    inject.mkdir()
    log: list[str] = []

    # F1, F2: true alignments
    n1 = subset(str(base / f"{s}.true.bam"), out / f"{s}.true.bam", planted, [F1], F2, "rb")
    # F2, F3: the pipeline's alignment
    aln = inject / f"{s}.md.bam"
    n3 = subset(sec["alignment"], aln, planted, [F3], F2, "rc", a.reference)
    # F2-F6: VCF
    vout_p = inject / f"{s}.deepvariant.vcf.gz"
    with (
        pysam.VariantFile(sec["raw_vcf"]) as vin,
        pysam.VariantFile(str(vout_p), "wz", header=vin.header) as vout,
    ):
        for rec in vin:
            k = (rec.chrom, rec.pos, rec.ref, rec.alts[0] if rec.alts else None)
            if k in (F2, F3, F4):
                log.append(f"removed {k}")
                continue
            if k == F5:
                rec.filter.clear()
                rec.filter.add("RefCall")
                log.append(f"FILTER RefCall {k}")
            if k == F6:
                rec.samples[0]["GT"] = (1, 1)
                log.append(f"GT 1/1 {k}")
            vout.write(rec)
    pysam.tabix_index(str(vout_p), preset="vcf", force=True)
    sec.update(alignment=str(aln), raw_vcf=str(vout_p))
    (sut / f"{s}.secondary.json").write_text(json.dumps(sec, indent=2))

    # F7-F10: findings
    fs = json.loads((base / "sut" / a.pipeline / f"{s}.findings.json").read_text())
    new, f10 = [], None
    for f in fs["findings"]:
        k = (f["chrom"], f["pos"], f["ref"], f["alt"])
        if k == F7:
            log.append(f"finding removed {k}")
            continue
        if k == F8:
            f.update(classification="uncertain_significance", reported=False)
            log.append(f"VUS, not reported {k}")
        if k == F9:
            f.update(reported=False)
            log.append(f"not reported {k}")
        if (
            f10 is None
            and f["classification"] == "benign"
            and f["chrom"] == "chr19"
            and 20_000_000 < f["pos"] < 30_000_000
        ):
            f.update(classification="pathogenic", reported=True)
            f10 = k
            log.append(f"false report {k}")
        new.append(f)
    fs["findings"] = new
    (sut / f"{s}.findings.json").write_text(json.dumps(fs))
    log += [
        f"true BAM: ALT reads dropped (F1, F2): {n1}",
        f"alignment: ALT reads dropped (F2, F3): {n3}",
    ]
    (inject / "injections.log").write_text("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()

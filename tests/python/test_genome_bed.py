from __future__ import annotations

from pathlib import Path


def test_genome_bed_primary_contigs_only(run_script, tmp_path: Path) -> None:
    fai = tmp_path / "ref.fa.fai"
    fai.write_text(
        "chr1\t1000\t0\t60\t61\n"
        "chr20\t2000\t1000\t60\t61\n"
        "chrX\t3000\t3000\t60\t61\n"
        "chrM\t16569\t6000\t60\t61\n"
        "chr1_random\t500\t9000\t60\t61\n"
        "chrUn_KN707896v1_decoy\t400\t9500\t60\t61\n"
        "chr1_alt\t300\t9900\t60\t61\n"
    )
    out = tmp_path / "genome.bed"
    run_script("genome_bed.py", "--fai", str(fai), "--out", str(out))
    lines = out.read_text().splitlines()
    assert lines == [
        "chr1\t0\t1000",
        "chr20\t0\t2000",
        "chrX\t0\t3000",
        "chrM\t0\t16569",
    ]

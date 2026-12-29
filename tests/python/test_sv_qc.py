from __future__ import annotations

import json
from pathlib import Path


def test_sv_qc_counts_types_sizes_and_genotypes(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "sv_qc"
    run_script(
        "sv_qc.py",
        "--vcf",
        str(fixtures / "sv_demo.vcf"),
        "--outdir",
        str(outdir),
        "--prefix",
        "S1",
    )
    payload = json.loads((outdir / "S1.sv_qc.json").read_text())
    assert payload["filter_policy"] == "PASS_only"
    assert payload["records_total"] == 7
    assert payload["records_evaluated"] == 6
    assert payload["records_excluded_by_filter"] == 1
    assert payload["metrics"]["sv_count"] == 6
    assert payload["metrics"]["median_abs_size_bp"] == 4000.0
    assert payload["by_type"] == {
        "DEL": 1,
        "DUP": 1,
        "INV": 1,
        "BND": 1,
        "INS": 2,
        "CNV": 0,
        "OTHER": 0,
    }
    assert payload["by_size_bin"] == {
        "<1kb": 2,
        "1-10kb": 1,
        "10-100kb": 2,
        ">=100kb": 0,
        "unknown": 1,
    }
    assert payload["by_filter"] == {"LowQual": 1, "PASS": 6}
    assert payload["samples"]["S1"] == {
        "called": 6,
        "het": 5,
        "hom_alt": 1,
        "other_alt": 0,
        "hom_ref": 0,
        "missing": 0,
    }
    assert any("BND" in note for note in payload["notes"])
    md = (outdir / "S1.sv_qc.md").read_text()
    assert "| DEL | 1 |" in md
    assert "| S1 | 6 | 5 | 1 |" in md


def test_sv_qc_include_filtered(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "sv_qc_all"
    run_script(
        "sv_qc.py",
        "--vcf",
        str(fixtures / "sv_demo.vcf"),
        "--outdir",
        str(outdir),
        "--prefix",
        "all",
        "--include-filtered",
    )
    payload = json.loads((outdir / "all.sv_qc.json").read_text())
    assert payload["filter_policy"] == "all_records"
    assert payload["records_evaluated"] == 7
    assert payload["by_type"]["DEL"] == 2
    assert payload["by_size_bin"]["1-10kb"] == 2
    assert payload["samples"]["S1"]["het"] == 6


def test_sv_qc_empty_vcf(run_script, tmp_path: Path) -> None:
    vcf = tmp_path / "empty.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    outdir = tmp_path / "empty_qc"
    run_script("sv_qc.py", "--vcf", str(vcf), "--outdir", str(outdir), "--prefix", "empty")
    payload = json.loads((outdir / "empty.sv_qc.json").read_text())
    assert payload["records_total"] == 0
    assert payload["metrics"]["median_abs_size_bp"] is None
    assert any("No SV records" in note for note in payload["notes"])

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path


def test_valid_trio_samplesheet(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "validated"
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(fixtures / "demo_samplesheet.csv"),
        "--outdir",
        str(outdir),
        "--assay",
        "wes",
        "--target-bed",
        str(fixtures / "targets.bed"),
        "--check-files",
    )
    assert "Validated 3 sample" in proc.stdout
    summary = json.loads((outdir / "validation_summary.json").read_text())
    assert summary["ok"] is True
    assert summary["n_samples"] == 3
    assert summary["n_families"] == 1
    assert summary["assays"] == ["wes"]
    with open(outdir / "validated_samplesheet.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["sample"] for row in rows] == ["CHILD", "FATHER", "MOTHER"]
    assert all(row["sex"] in {"XX", "XY", "NA"} for row in rows)
    ped = (outdir / "family.ped").read_text().strip().splitlines()
    assert ped[0].startswith("#family_id")
    assert any("CHILD\tFATHER\tMOTHER\t1\t2" in line for line in ped)


def _write_csv(path: Path, rows: list[dict[str, str]]) -> Path:
    columns = [
        "sample",
        "fastq_1",
        "fastq_2",
        "assay",
        "sex",
        "status",
        "family_id",
        "mother_id",
        "father_id",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, "") for col in columns})
    return path


def test_rejects_mixed_assay(fixtures: Path, run_script, tmp_path: Path) -> None:
    base = {
        "fastq_1": str(fixtures / "fastq/CHILD_R1.fastq.gz"),
        "fastq_2": str(fixtures / "fastq/CHILD_R2.fastq.gz"),
        "sex": "XY",
        "status": "affected",
        "family_id": "F1",
    }
    path = _write_csv(
        tmp_path / "mixed.csv",
        [
            {**base, "sample": "S1", "assay": "wes"},
            {**base, "sample": "S2", "assay": "wgs"},
        ],
    )
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(path),
        "--outdir",
        str(tmp_path / "out"),
        "--target-bed",
        str(fixtures / "targets.bed"),
        check=False,
    )
    assert proc.returncode == 1
    assert "mixed assays" in proc.stderr


def test_rejects_wrong_parent_sex(fixtures: Path, run_script, tmp_path: Path) -> None:
    base = {
        "fastq_1": str(fixtures / "fastq/CHILD_R1.fastq.gz"),
        "fastq_2": str(fixtures / "fastq/CHILD_R2.fastq.gz"),
        "assay": "wes",
        "family_id": "F1",
    }
    path = _write_csv(
        tmp_path / "sex.csv",
        [
            {**base, "sample": "CHILD", "sex": "XY", "status": "affected", "mother_id": "MOM", "father_id": "DAD"},
            {**base, "sample": "MOM", "sex": "XY", "status": "unaffected"},
            {**base, "sample": "DAD", "sex": "XY", "status": "unaffected"},
        ],
    )
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(path),
        "--outdir",
        str(tmp_path / "out"),
        "--target-bed",
        str(fixtures / "targets.bed"),
        check=False,
    )
    assert proc.returncode == 1
    assert "expected XX" in proc.stderr


def test_rejects_missing_parent(fixtures: Path, run_script, tmp_path: Path) -> None:
    base = {
        "fastq_1": str(fixtures / "fastq/CHILD_R1.fastq.gz"),
        "fastq_2": str(fixtures / "fastq/CHILD_R2.fastq.gz"),
        "assay": "wes",
        "family_id": "F1",
        "sex": "XY",
        "status": "affected",
    }
    path = _write_csv(
        tmp_path / "parent.csv",
        [{**base, "sample": "CHILD", "mother_id": "MISSING"}],
    )
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(path),
        "--outdir",
        str(tmp_path / "out"),
        "--target-bed",
        str(fixtures / "targets.bed"),
        check=False,
    )
    assert proc.returncode == 1
    assert "is not present in samplesheet" in proc.stderr


def test_wes_requires_target_bed(fixtures: Path, run_script, tmp_path: Path) -> None:
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(fixtures / "demo_samplesheet.csv"),
        "--outdir",
        str(tmp_path / "out"),
        "--assay",
        "wes",
        check=False,
    )
    assert proc.returncode == 1
    assert "--target-bed" in proc.stderr


def _write_fastq_gz(path: Path, header: str, seq: str = "ACGT", qual: str = "IIII") -> None:
    with gzip.open(path, "wt", encoding="ascii") as handle:
        handle.write(f"{header}\n{seq}\n+\n{qual}\n")


def test_rejects_malformed_fastq_quality_length(fixtures: Path, run_script, tmp_path: Path) -> None:
    bad = tmp_path / "bad_R1.fastq.gz"
    _write_fastq_gz(bad, "@read1", "ACGT", "III")
    path = _write_csv(
        tmp_path / "bad_fastq.csv",
        [
            {
                "sample": "S1",
                "fastq_1": str(bad),
                "fastq_2": str(fixtures / "fastq/CHILD_R2.fastq.gz"),
                "assay": "wes",
                "sex": "XY",
                "status": "unknown",
                "family_id": "S1",
            }
        ],
    )
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(path),
        "--outdir",
        str(tmp_path / "out"),
        "--assay",
        "wes",
        "--target-bed",
        str(fixtures / "targets.bed"),
        "--check-files",
        check=False,
    )
    assert proc.returncode == 1
    assert "quality length" in proc.stderr


def test_warns_on_mismatched_first_read_ids(fixtures: Path, run_script, tmp_path: Path) -> None:
    r1 = tmp_path / "r1.fastq.gz"
    r2 = tmp_path / "r2.fastq.gz"
    _write_fastq_gz(r1, "@read1")
    _write_fastq_gz(r2, "@read2")
    path = _write_csv(
        tmp_path / "mismatch.csv",
        [
            {
                "sample": "S1",
                "fastq_1": str(r1),
                "fastq_2": str(r2),
                "assay": "wes",
                "sex": "XY",
                "status": "unknown",
                "family_id": "S1",
            }
        ],
    )
    proc = run_script(
        "validate_samplesheet.py",
        "--input",
        str(path),
        "--outdir",
        str(tmp_path / "out"),
        "--assay",
        "wes",
        "--target-bed",
        str(fixtures / "targets.bed"),
        "--check-files",
        check=False,
    )
    assert proc.returncode == 0
    assert "first read IDs differ" in proc.stdout + proc.stderr

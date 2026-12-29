from __future__ import annotations

import csv
from pathlib import Path


def test_parse_happy_summary(run_script, tmp_path: Path) -> None:
    csv_path = tmp_path / "happy.summary.csv"
    columns = [
        "Type", "Filter", "TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL",
        "QUERY.TP", "QUERY.FP", "QUERY.UNK", "METRIC.Recall", "METRIC.Precision", "METRIC.F1_Score",
    ]
    rows = [
        ["SNP", "ALL", "100", "99", "1", "101", "99", "2", "0", "0.99", "0.980198", "0.985074"],
        ["SNP", "PASS", "100", "98", "2", "100", "98", "2", "0", "0.98", "0.98", "0.98"],
        ["INDEL", "PASS", "20", "18", "2", "22", "18", "4", "0", "0.9", "0.818181", "0.857142"],
    ]
    with open(csv_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)
    outdir = tmp_path / "bench"
    run_script(
        "parse_happy_summary.py",
        "--summary",
        str(csv_path),
        "--outdir",
        str(outdir),
        "--filter",
        "PASS",
    )
    with open(outdir / "benchmark.benchmark_metrics.tsv", newline="") as handle:
        parsed = list(csv.DictReader(handle, delimiter="\t"))
    assert len(parsed) == 2
    assert parsed[0]["Type"] == "SNP"
    assert float(parsed[0]["Recall"]) == 0.98
    assert float(parsed[0]["Precision"]) == 0.98
    assert float(parsed[0]["F1"]) == 0.98
    assert parsed[1]["Type"] == "INDEL"
    md = (outdir / "benchmark.benchmark_metrics.md").read_text()
    assert "| SNP | 98 | 2 | 98 | 2 | 0.98 | 0.98 | 0.98 |" in md


def test_happy_computes_metrics_when_columns_absent(run_script, tmp_path: Path) -> None:
    csv_path = tmp_path / "summary.csv"
    csv_path.write_text(
        "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TP,QUERY.FP\n"
        "SNP,PASS,90,10,90,10\n"
    )
    outdir = tmp_path / "bench"
    run_script("parse_happy_summary.py", "--summary", str(csv_path), "--outdir", str(outdir))
    with open(outdir / "benchmark.benchmark_metrics.tsv", newline="") as handle:
        parsed = list(csv.DictReader(handle, delimiter="\t"))
    assert abs(float(parsed[0]["Recall"]) - 0.9) < 1e-9
    assert abs(float(parsed[0]["Precision"]) - 0.9) < 1e-9
    assert abs(float(parsed[0]["F1"]) - 0.9) < 1e-9

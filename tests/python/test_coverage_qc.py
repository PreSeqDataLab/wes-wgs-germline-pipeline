from __future__ import annotations

import json
from pathlib import Path

from coverage_qc import breadth_from_dist, parse_global_dist, parse_hsmetrics, parse_regions_bed


def test_wes_child_qc_passes(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "qc"
    run_script(
        "coverage_qc.py",
        "--sample",
        "CHILD",
        "--assay",
        "wes",
        "--mosdepth-summary",
        str(fixtures / "wes_summary.txt"),
        "--regions",
        str(fixtures / "wes_regions.bed.gz"),
        "--hsmetrics",
        str(fixtures / "hsmetrics_CHILD.txt"),
        "--target-bed",
        str(fixtures / "targets.bed"),
        "--outdir",
        str(outdir),
    )
    payload = json.loads((outdir / "CHILD.coverage_qc.json").read_text())
    assert payload["status"] == "pass"
    assert payload["thresholds"]["target_mean_depth"] == 30.0
    metrics = payload["metrics"]
    assert metrics["global_mean_depth"] == 112.3
    assert metrics["target_mean_depth"] == 118.5
    assert abs(metrics["target_breadth_20x"] - 0.972) < 1e-6
    assert abs(metrics["target_breadth_30x"] - 0.89) < 1e-6
    assert abs(metrics["on_target_rate"] - 0.82) < 1e-6
    assert metrics["target_median_region_depth"] is not None
    assert all(check["pass"] for check in payload["checks"])


def test_wes_father_qc_fails(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "qc"
    run_script(
        "coverage_qc.py",
        "--sample",
        "FATHER",
        "--assay",
        "wes",
        "--mosdepth-summary",
        str(fixtures / "wes_summary.txt"),
        "--regions",
        str(fixtures / "wes_regions.bed.gz"),
        "--hsmetrics",
        str(fixtures / "hsmetrics_FATHER.txt"),
        "--outdir",
        str(outdir),
    )
    payload = json.loads((outdir / "FATHER.coverage_qc.json").read_text())
    assert payload["status"] == "fail"
    failed = {check["name"] for check in payload["checks"] if not check["pass"]}
    assert {"on_target_rate", "target_breadth_30x"} <= failed


def test_wgs_qc_from_summary(run_script, tmp_path: Path) -> None:
    summary = tmp_path / "wgs_summary.txt"
    summary.write_text(
        "chrom\tlength\tbases\tmean\tmin\tmax\t1X\t10X\t20X\t30X\n"
        "total\t3000000000\t3000000000\t32.5\t0\t120\t0.99\t0.97\t0.90\t0.75\n"
    )
    outdir = tmp_path / "qc"
    run_script(
        "coverage_qc.py",
        "--sample",
        "WGS1",
        "--assay",
        "wgs",
        "--mosdepth-summary",
        str(summary),
        "--outdir",
        str(outdir),
    )
    payload = json.loads((outdir / "WGS1.coverage_qc.json").read_text())
    assert payload["status"] == "pass"
    assert payload["metrics"]["global_mean_depth"] == 32.5
    assert abs(payload["metrics"]["global_breadth_20x"] - 0.90) < 1e-6


def test_global_dist_exact_and_cumulative(tmp_path: Path) -> None:
    exact = tmp_path / "exact.txt"
    exact.write_text("total\t0\t0.1\ntotal\t5\t0.2\ntotal\t10\t0.2\ntotal\t25\t0.5\n")
    dist = parse_global_dist(str(exact))
    assert abs(breadth_from_dist(dist, 20) - 0.5) < 1e-9
    assert abs(breadth_from_dist(dist, 10) - 0.7) < 1e-9
    assert abs(breadth_from_dist(dist, 1) - 0.9) < 1e-9

    cumulative = tmp_path / "cumulative.txt"
    cumulative.write_text("total\t0\t1.0\ntotal\t10\t0.9\ntotal\t20\t0.7\ntotal\t30\t0.5\n")
    dist2 = parse_global_dist(str(cumulative))
    assert abs(breadth_from_dist(dist2, 20) - 0.7) < 1e-9
    assert abs(breadth_from_dist(dist2, 10) - 0.9) < 1e-9


def test_threshold_override_flags_failure(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "qc"
    run_script(
        "coverage_qc.py",
        "--sample",
        "CHILD",
        "--assay",
        "wes",
        "--mosdepth-summary",
        str(fixtures / "wes_summary.txt"),
        "--regions",
        str(fixtures / "wes_regions.bed.gz"),
        "--hsmetrics",
        str(fixtures / "hsmetrics_CHILD.txt"),
        "--target-mean-depth",
        "200",
        "--outdir",
        str(outdir),
    )
    payload = json.loads((outdir / "CHILD.coverage_qc.json").read_text())
    assert payload["status"] == "fail"
    assert payload["thresholds"]["target_mean_depth"] == 200.0
    failed = {check["name"] for check in payload["checks"] if not check["pass"]}
    assert "target_mean_depth" in failed


def test_hsmetrics_parser(fixtures: Path) -> None:
    metrics = parse_hsmetrics(str(fixtures / "hsmetrics_MOTHER.txt"))
    assert metrics["MEAN_TARGET_COVERAGE"] == 110.2
    assert abs(metrics["ON_TARGET_RATE"] - 0.80) < 1e-9
    regions = parse_regions_bed(str(fixtures / "wes_regions.bed.gz"))
    assert regions["n_regions"] == 20
    assert abs(regions["low_coverage_fraction"] - 0.05) < 1e-9

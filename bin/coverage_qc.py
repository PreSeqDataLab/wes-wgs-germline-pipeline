#!/usr/bin/env python3
"""Summarise WES/WGS coverage QC from mosdepth and Picard HsMetrics outputs.

The script parses the tool outputs produced by the Nextflow workflow and
produces a machine-readable per-sample QC JSON plus pass/fail checks. Default
thresholds are deliberately explicit and configurable from the command line;
they are demonstration defaults, not a regulatory clinical specification.
"""

from __future__ import annotations

import argparse
import math
import os
import statistics
import sys
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import open_text, parse_float, write_json  # noqa: E402

DEFAULT_THRESHOLDS: dict[str, dict[str, float]] = {
    "wes": {
        "target_mean_depth": 30.0,
        "target_breadth_20x": 0.95,
        "target_breadth_30x": 0.80,
        "on_target_rate": 0.60,
        "max_low_coverage_fraction": 0.05,
    },
    "wgs": {
        "global_mean_depth": 25.0,
        "global_breadth_20x": 0.85,
        "global_breadth_10x": 0.95,
    },
}


def _normalize_fraction(value: float | None) -> float | None:
    if value is None:
        return None
    if 1.0 < value <= 100.0:
        return value / 100.0
    return value


def parse_mosdepth_summary(path: str) -> dict[str, float]:
    """Parse ``mosdepth`` summary.txt for the total (genome-wide) row."""
    if not path or not os.path.exists(path):
        return {}
    header: list[str] | None = None
    rows: list[list[str]] = []
    with open_text(path) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                stripped = stripped.lstrip("#").strip()
            tokens = stripped.split()
            if not tokens:
                continue
            lower = [t.lower() for t in tokens]
            if header is None and any(tok in {"chrom", "length", "bases", "mean"} for tok in lower):
                header = lower
                continue
            rows.append(tokens)
    if not rows:
        return {}
    total_row = next((r for r in rows if r[0].lower() == "total"), rows[0])
    if header is None:
        header = ["chrom", "length", "bases", "mean", "min", "max"]
        for idx, col in enumerate(total_row):
            if idx < len(header):
                continue
            header.append(col.lower())
    result: dict[str, float] = {}
    for key, value in zip(header, total_row, strict=False):
        if key == "length":
            continue
        parsed = parse_float(value)
        if parsed is not None:
            result[key] = parsed
    # Threshold columns (1X, 10X, 20X, 30X) are reported as fractions.
    for key in list(result):
        if key.endswith("x") and key[:-1].isdigit():
            result[key] = _normalize_fraction(result[key]) or 0.0
    return result


def parse_global_dist(path: str) -> dict[int, float]:
    """Parse mosdepth global distribution into ``{depth: fraction}``.

    Accepts both exact-depth fractions (sum ~1) and cumulative distributions
    (fraction of bases at or above a depth). The return value is normalised to
    *exact-depth* fractions so ``breadth_at`` can sum ``depth >= threshold``.
    """
    if not path or not os.path.exists(path):
        return {}
    total_rows: list[tuple[float, float]] = []
    all_rows: list[tuple[float, float]] = []
    with open_text(path) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                stripped = stripped.lstrip("#").strip()
            tokens = stripped.split()
            if not tokens:
                continue
            if any(ch.isalpha() for ch in tokens[0]) and len(tokens) >= 2 and (
                "depth" in tokens[0].lower() or "chrom" in tokens[0].lower()
            ):
                if any(t.lower() in {"depth", "coverage", "proportion", "fraction"} for t in tokens[1:]):
                    continue
            numbers = [parse_float(t) for t in tokens]
            # Typical form: total <depth> <fraction>
            if len(tokens) >= 3 and numbers[1] is not None and numbers[2] is not None:
                pair = (numbers[1], numbers[2])
                all_rows.append(pair)
                if tokens[0].lower() == "total":
                    total_rows.append(pair)
            elif len(tokens) >= 2 and numbers[0] is not None and numbers[1] is not None:
                pair = (numbers[0], numbers[1])
                all_rows.append(pair)
                if len(total_rows) == 0 and len(tokens) == 2:
                    total_rows.append(pair)
    rows = total_rows or all_rows
    # Deduplicate/sort depths.
    merged: dict[int, float] = {}
    for depth, value in rows:
        if depth is None or value is None or not math.isfinite(depth) or not math.isfinite(value):
            continue
        if depth < 0 or depth > 100000:
            continue
        d = int(round(depth))
        merged[d] = merged.get(d, 0.0) + value
    if not merged:
        return {}
    ordered = sorted(merged.items())
    values = [v for _, v in ordered]
    total = sum(values)
    if total <= 0:
        return {}
    # Cumulative mosdepth distribution: values are monotonically non-increasing
    # and begin near 1.0.
    monotonic_dec = all(values[i] >= values[i + 1] - 1e-9 for i in range(len(values) - 1))
    if monotonic_dec and values[0] > 0.5 and total > 1.2:
        # Convert fraction >= depth to exact depth fraction.
        exact: dict[int, float] = {}
        # Value at depth d is P(coverage >= d). At the largest depth, tail.
        for i, (d, v) in enumerate(ordered):
            next_v = ordered[i + 1][1] if i + 1 < len(ordered) else 0.0
            exact[d] = max(0.0, v - next_v)
        return exact
    # Exact distribution; normalise if percentages were written.
    if total > 1.05:
        values = [v / total for v in values]
    return {d: v for (d, _), v in zip(ordered, values, strict=False)}


def breadth_from_dist(dist: dict[int, float], threshold: int) -> float | None:
    if not dist:
        return None
    return min(1.0, max(0.0, sum(v for d, v in dist.items() if d >= threshold)))


def parse_regions_bed(path: str) -> dict[str, Any]:
    if not path or not os.path.exists(path):
        return {}
    means: list[tuple[int, float]] = []
    with open_text(path) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or stripped.startswith("track"):
                continue
            tokens = stripped.split()
            if len(tokens) < 4:
                continue
            try:
                start = int(tokens[1])
                end = int(tokens[2])
            except ValueError:
                continue
            mean = parse_float(tokens[3])
            if mean is None or end <= start:
                continue
            means.append((end - start, mean))
    if not means:
        return {}
    total_bp = sum(length for length, _ in means)
    weighted_mean = sum(length * mean for length, mean in means) / total_bp if total_bp else None
    region_values = [mean for _, mean in means]
    low_bp = sum(length for length, mean in means if mean < 10.0)
    return {
        "n_regions": len(means),
        "total_bp": total_bp,
        "mean_depth": weighted_mean,
        "median_region_depth": statistics.median(region_values) if region_values else None,
        "low_coverage_fraction": low_bp / total_bp if total_bp else None,
        "regions_below_10x_fraction": sum(1 for m in region_values if m < 10.0) / len(region_values),
    }


def parse_hsmetrics(path: str) -> dict[str, float]:
    if not path or not os.path.exists(path):
        return {}
    with open_text(path) as handle:
        lines = [line.rstrip("\n") for line in handle]
    header_idx = None
    for idx, line in enumerate(lines):
        if "ON_TARGET_BASES" in line or "PCT_TARGET_BASES_20X" in line:
            header_idx = idx
            break
    if header_idx is None:
        return {}
    header = lines[header_idx].split("\t")
    if len(header) == 1:
        header = lines[header_idx].split()
    value_idx = None
    for idx in range(header_idx + 1, len(lines)):
        if lines[idx].strip():
            value_idx = idx
            break
    if value_idx is None:
        return {}
    values = lines[value_idx].split("\t")
    if len(values) == 1:
        values = lines[value_idx].split()
    metrics: dict[str, float] = {}
    for key, raw in zip(header, values, strict=False):
        parsed = parse_float(raw)
        if parsed is not None:
            metrics[key.strip()] = parsed
    for key in list(metrics):
        if key.startswith("PCT_") or key.startswith("PCT_"):
            metrics[key] = _normalize_fraction(metrics[key]) or 0.0
    if "ON_TARGET_BASES" in metrics and "PF_BASES_ALIGNED" in metrics and metrics["PF_BASES_ALIGNED"] > 0:
        metrics["ON_TARGET_RATE"] = metrics["ON_TARGET_BASES"] / metrics["PF_BASES_ALIGNED"]
    elif "ON_TARGET_BASES" in metrics and "PF_BASES" in metrics and metrics["PF_BASES"] > 0:
        metrics["ON_TARGET_RATE"] = metrics["ON_TARGET_BASES"] / metrics["PF_BASES"]
    return metrics


def build_checks(
    assay: str,
    metrics: dict[str, float | None],
    thresholds: dict[str, float],
) -> tuple[list[dict[str, Any]], list[str]]:
    checks: list[dict[str, Any]] = []
    notes: list[str] = []

    def add(name: str, value: float | None, threshold: float, op: str) -> None:
        if value is None:
            notes.append(f"{name}: not available; check skipped")
            return
        passed = value >= threshold if op == ">=" else value <= threshold
        checks.append(
            {
                "name": name,
                "value": round(value, 6),
                "threshold": threshold,
                "operator": op,
                "pass": bool(passed),
            }
        )

    if assay == "wes":
        add("target_mean_depth", metrics.get("target_mean_depth"), thresholds["target_mean_depth"], ">=")
        add("target_breadth_20x", metrics.get("target_breadth_20x"), thresholds["target_breadth_20x"], ">=")
        add("target_breadth_30x", metrics.get("target_breadth_30x"), thresholds["target_breadth_30x"], ">=")
        add("on_target_rate", metrics.get("on_target_rate"), thresholds["on_target_rate"], ">=")
        add(
            "low_coverage_fraction",
            metrics.get("low_coverage_fraction"),
            thresholds["max_low_coverage_fraction"],
            "<=",
        )
    else:
        add("global_mean_depth", metrics.get("global_mean_depth"), thresholds["global_mean_depth"], ">=")
        add("global_breadth_20x", metrics.get("global_breadth_20x"), thresholds["global_breadth_20x"], ">=")
        add("global_breadth_10x", metrics.get("global_breadth_10x"), thresholds["global_breadth_10x"], ">=")
    return checks, notes


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--assay", required=True, choices=["wes", "wgs"])
    parser.add_argument("--mosdepth-summary", default="")
    parser.add_argument("--global-dist", default="")
    parser.add_argument("--regions", default="")
    parser.add_argument("--hsmetrics", default="")
    parser.add_argument("--target-bed", default="")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--target-mean-depth", type=float)
    parser.add_argument("--target-breadth-20x", type=float)
    parser.add_argument("--target-breadth-30x", type=float)
    parser.add_argument("--on-target-rate", type=float)
    parser.add_argument("--max-low-coverage-fraction", type=float)
    parser.add_argument("--global-mean-depth", type=float)
    parser.add_argument("--global-breadth-20x", type=float)
    parser.add_argument("--global-breadth-10x", type=float)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    summary = parse_mosdepth_summary(args.mosdepth_summary)
    dist = parse_global_dist(args.global_dist)
    regions = parse_regions_bed(args.regions)
    hsmetrics = parse_hsmetrics(args.hsmetrics)

    # Global metrics.
    global_mean = summary.get("mean")
    if global_mean is None:
        mean_metric = next((v for k, v in summary.items() if k == "mean"), None)
        global_mean = mean_metric
    global_breadth: dict[str, float | None] = {}
    for th in (1, 10, 20, 30):
        summary_key = f"{th}x"
        value = summary.get(summary_key) if summary_key in summary else breadth_from_dist(dist, th)
        # If summary has threshold columns but no global dist, use them.
        if value is None and summary_key in summary:
            value = summary[summary_key]
        global_breadth[f"global_breadth_{th}x"] = value

    # Target metrics (WES).
    target_mean = None
    target_breadth_20x = None
    target_breadth_30x = None
    low_cov_fraction = None
    on_target_rate = None
    if regions:
        target_mean = regions.get("mean_depth")
        low_cov_fraction = regions.get("low_coverage_fraction")
    if hsmetrics:
        if hsmetrics.get("MEAN_TARGET_COVERAGE") is not None:
            target_mean = hsmetrics["MEAN_TARGET_COVERAGE"]
        if hsmetrics.get("PCT_TARGET_BASES_20X") is not None:
            target_breadth_20x = hsmetrics["PCT_TARGET_BASES_20X"]
        if hsmetrics.get("PCT_TARGET_BASES_30X") is not None:
            target_breadth_30x = hsmetrics["PCT_TARGET_BASES_30X"]
        if hsmetrics.get("ON_TARGET_RATE") is not None:
            on_target_rate = hsmetrics["ON_TARGET_RATE"]
    if target_mean is None and args.assay == "wes" and regions:
        target_mean = regions.get("mean_depth")

    metrics: dict[str, float | None] = {
        "global_mean_depth": global_mean,
        "global_breadth_1x": global_breadth["global_breadth_1x"],
        "global_breadth_10x": global_breadth["global_breadth_10x"],
        "global_breadth_20x": global_breadth["global_breadth_20x"],
        "global_breadth_30x": global_breadth["global_breadth_30x"],
        "target_mean_depth": target_mean,
        "target_median_region_depth": regions.get("median_region_depth") if regions else None,
        "target_breadth_20x": target_breadth_20x,
        "target_breadth_30x": target_breadth_30x,
        "n_target_regions": regions.get("n_regions") if regions else None,
        "low_coverage_fraction": low_cov_fraction,
        "regions_below_10x_fraction": regions.get("regions_below_10x_fraction") if regions else None,
        "on_target_rate": on_target_rate,
    }

    thresholds = dict(DEFAULT_THRESHOLDS[args.assay])
    overrides = {
        "target_mean_depth": args.target_mean_depth,
        "target_breadth_20x": args.target_breadth_20x,
        "target_breadth_30x": args.target_breadth_30x,
        "on_target_rate": args.on_target_rate,
        "max_low_coverage_fraction": args.max_low_coverage_fraction,
        "global_mean_depth": args.global_mean_depth,
        "global_breadth_20x": args.global_breadth_20x,
        "global_breadth_10x": args.global_breadth_10x,
    }
    for key, value in overrides.items():
        if value is not None:
            thresholds[key] = value

    checks, notes = build_checks(args.assay, metrics, thresholds)
    failed = [c for c in checks if not c["pass"]]
    expected = {
        "wes": {"target_mean_depth", "target_breadth_20x", "target_breadth_30x", "on_target_rate", "low_coverage_fraction"},
        "wgs": {"global_mean_depth", "global_breadth_10x", "global_breadth_20x"},
    }[args.assay]
    available = {c["name"] for c in checks}
    missing = sorted(expected - available)
    if failed:
        status = "fail"
    elif missing:
        status = "warn"
        notes.extend(f"expected metric missing: {m}" for m in missing)
    else:
        status = "pass"

    if not any(v is not None for k, v in metrics.items() if k.startswith(("global_", "target_"))):
        status = "fail"
        notes.append("no coverage metrics could be parsed from the supplied inputs")

    payload = {
        "sample": args.sample,
        "assay": args.assay,
        "status": status,
        "metrics": {k: (round(v, 6) if isinstance(v, float) else v) for k, v in metrics.items()},
        "thresholds": thresholds,
        "checks": checks,
        "missing_metrics": missing,
        "notes": notes,
        "inputs": {
            "mosdepth_summary": os.path.basename(args.mosdepth_summary) if args.mosdepth_summary else None,
            "global_dist": os.path.basename(args.global_dist) if args.global_dist else None,
            "regions": os.path.basename(args.regions) if args.regions else None,
            "hsmetrics": os.path.basename(args.hsmetrics) if args.hsmetrics else None,
            "target_bed": os.path.basename(args.target_bed) if args.target_bed else None,
        },
        "hsmetrics_selected": {
            k: hsmetrics[k]
            for k in (
                "MEAN_TARGET_COVERAGE",
                "MEDIAN_TARGET_COVERAGE",
                "PCT_TARGET_BASES_10X",
                "PCT_TARGET_BASES_20X",
                "PCT_TARGET_BASES_30X",
                "PCT_SELECTED_BASES",
                "ON_TARGET_BASES",
                "PF_BASES_ALIGNED",
                "ON_TARGET_RATE",
                "FOLD_80_BASE_PENALTY",
            )
            if k in hsmetrics
        },
    }
    os.makedirs(args.outdir, exist_ok=True)
    out_path = os.path.join(args.outdir, f"{args.sample}.coverage_qc.json")
    write_json(out_path, payload)
    print(f"{args.sample}: coverage QC status={status} (wrote {out_path})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

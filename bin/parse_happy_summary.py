#!/usr/bin/env python3
"""Convert a hap.py/vcfeval summary CSV into tidy metrics for GIAB benchmarking.

This does not run hap.py; it parses the ``*.summary.csv`` produced by Illumina
hap.py (or compatible vcfeval output) so that precision/recall/F1 can be
reported in a small TSV/JSON/Markdown table.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import parse_float, write_json, write_tsv  # noqa: E402

COLUMNS = [
    "Type",
    "Filter",
    "Truth_TP",
    "Truth_FN",
    "Query_TP",
    "Query_FP",
    "Precision",
    "Recall",
    "F1",
    "Source",
]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", required=True, help="hap.py summary CSV.")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="benchmark")
    parser.add_argument("--filter", default="PASS", help="Filter row to extract (PASS or ALL).")
    return parser.parse_args(argv)


def get_any(row: dict[str, str], names: list[str]) -> str:
    for name in names:
        if name in row and row[name] not in {"", ".", "NA"}:
            return row[name]
    lower = {k.lower(): v for k, v in row.items()}
    for name in names:
        value = lower.get(name.lower())
        if value not in {None, "", ".", "NA"}:
            return value
    return ""


def extract_row(row: dict[str, str], selected_filter: str) -> dict[str, Any] | None:
    type_value = get_any(row, ["Type", "type"]).strip() or "UNKNOWN"
    filter_value = get_any(row, ["Filter", "filter"]).strip() or "ALL"
    if selected_filter and filter_value.upper() != selected_filter.upper():
        return None
    truth_tp = parse_float(get_any(row, ["TRUTH.TP", "Truth.TP", "TP"]))
    truth_fn = parse_float(get_any(row, ["TRUTH.FN", "Truth.FN", "FN"]))
    query_tp = parse_float(get_any(row, ["QUERY.TP", "Query.TP", "TP"]) )
    query_fp = parse_float(get_any(row, ["QUERY.FP", "Query.FP", "FP"]))
    recall = parse_float(get_any(row, ["METRIC.Recall", "Recall", "recall"]))
    precision = parse_float(get_any(row, ["METRIC.Precision", "Precision", "precision"]))
    f1 = parse_float(get_any(row, ["METRIC.F1_Score", "F1", "F1_Score", "f1"]))
    if recall is None and truth_tp is not None and truth_fn is not None and truth_tp + truth_fn > 0:
        recall = truth_tp / (truth_tp + truth_fn)
    if precision is None and query_tp is not None and query_fp is not None and query_tp + query_fp > 0:
        precision = query_tp / (query_tp + query_fp)
    if f1 is None and recall is not None and precision is not None and (precision + recall) > 0:
        f1 = 2 * precision * recall / (precision + recall)
    return {
        "Type": type_value,
        "Filter": filter_value,
        "Truth_TP": int(truth_tp) if truth_tp is not None else "",
        "Truth_FN": int(truth_fn) if truth_fn is not None else "",
        "Query_TP": int(query_tp) if query_tp is not None else "",
        "Query_FP": int(query_fp) if query_fp is not None else "",
        "Precision": round(precision, 6) if precision is not None else "",
        "Recall": round(recall, 6) if recall is not None else "",
        "F1": round(f1, 6) if f1 is not None else "",
    }


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    with open(args.summary, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = []
        for raw in reader:
            cleaned = {(k or "").strip(): (v or "").strip() for k, v in raw.items()}
            extracted = extract_row(cleaned, args.filter)
            if extracted is not None:
                extracted["Source"] = os.path.basename(args.summary)
                rows.append(extracted)
    if not rows:
        print(
            f"ERROR: no rows with Filter={args.filter!r} found in {args.summary}",
            file=sys.stderr,
        )
        return 1
    out_tsv = os.path.join(args.outdir, f"{args.prefix}.benchmark_metrics.tsv")
    write_tsv(out_tsv, rows, COLUMNS)
    payload = {"summary_csv": args.summary, "filter": args.filter, "metrics": rows}
    write_json(os.path.join(args.outdir, f"{args.prefix}.benchmark_metrics.json"), payload)
    lines = [
        f"# GIAB benchmark summary ({args.filter})",
        "",
        "| Type | Truth TP | Truth FN | Query TP | Query FP | Precision | Recall | F1 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        lines.append(
            "| {Type} | {Truth_TP} | {Truth_FN} | {Query_TP} | {Query_FP} | {Precision} | {Recall} | {F1} |".format(
                **row
            )
        )
    lines.append("")
    md_path = os.path.join(args.outdir, f"{args.prefix}.benchmark_metrics.md")
    with open(md_path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(lines))
    print(f"Parsed {len(rows)} row(s) -> {out_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

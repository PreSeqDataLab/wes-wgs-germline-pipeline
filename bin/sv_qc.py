#!/usr/bin/env python3
"""Summarise structural variant calls (e.g. Manta diploid SV VCF) for QC.

The script counts SV classes (DEL/DUP/INV/BND/INS), records filtered out by
the VCF FILTER column, approximate size bins and per-sample genotype states.
It is intentionally lightweight and dependency-free; it does not perform SV
annotation or clinical classification.
"""

from __future__ import annotations

import argparse
import os
import statistics
import sys
from collections import Counter, defaultdict
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import (  # noqa: E402
    VCFReader,
    parse_int,
    parse_sample_field,
    write_json,
)

SV_TYPES = ("DEL", "DUP", "INV", "BND", "INS", "CNV", "OTHER")
SIZE_BINS = ("<1kb", "1-10kb", "10-100kb", ">=100kb", "unknown")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="Input SV VCF (.vcf or .vcf.gz).")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="", help="Output prefix (default: VCF basename).")
    parser.add_argument(
        "--include-filtered",
        action="store_true",
        help="Evaluate records with non-PASS FILTER values (default: PASS or '.' only).",
    )
    return parser.parse_args(argv)


def derive_prefix(vcf: str, requested: str) -> str:
    if requested:
        return requested
    name = os.path.basename(vcf)
    for suffix in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf.gz", ".bcf"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def derive_sv_type(info: dict[str, str | bool], ref: str, alt: str) -> str:
    raw = info.get("SVTYPE")
    if isinstance(raw, str) and raw.strip():
        svtype = raw.strip().upper()
        if svtype in {"DEL", "DUP", "INV", "BND", "INS", "CNV"}:
            return svtype
        if svtype in {"DUP:TANDEM", "DUP:INT"}:
            return "DUP"
        if svtype in {"CTX", "ITX"}:
            return "BND"
        return "OTHER"
    upper_alt = alt.strip().upper()
    if upper_alt.startswith("<") and upper_alt.endswith(">"):
        token = upper_alt[1:-1].split(":")[0]
        if token in SV_TYPES:
            return token
    if "[" in alt or "]" in alt:
        return "BND"
    if len(alt) != len(ref) and all(base in "ACGTN" for base in (ref + alt).upper()):
        return "INS" if len(alt) > len(ref) else "DEL"
    return "OTHER"


def derive_abs_size(info: dict[str, str | bool], svtype: str, pos: int, ref: str, alt: str) -> int | None:
    if svtype == "BND":
        return None
    svlen_raw = info.get("SVLEN")
    if isinstance(svlen_raw, str) and svlen_raw.strip():
        first = svlen_raw.split(",")[0].strip()
        try:
            value = abs(int(float(first)))
            if value > 0:
                return value
        except ValueError:
            pass
    end = parse_int(info.get("END"))
    if end is not None and end >= pos:
        size = end - pos + 1
        if svtype == "INS":
            # END is often omitted for insertions; if present, keep it.
            return size
        return size
    if svtype == "INS" and "[" not in alt and "]" not in alt and not alt.startswith("<"):
        return abs(len(alt) - len(ref))
    if svtype == "DEL" and "[" not in alt and "]" not in alt and not alt.startswith("<"):
        return abs(len(ref) - len(alt))
    return None


def size_bin(size: int | None) -> str:
    if size is None:
        return "unknown"
    if size < 1_000:
        return "<1kb"
    if size < 10_000:
        return "1-10kb"
    if size < 100_000:
        return "10-100kb"
    return ">=100kb"


def render_markdown(prefix: str, payload: dict[str, Any]) -> str:
    metrics = payload["metrics"]
    lines = [
        f"# SV QC: {prefix}",
        "",
        f"- VCF: `{payload['vcf']}`",
        f"- Filter policy: `{payload['filter_policy']}`",
        "",
        "| Metric | Value |",
        "| --- | --- |",
    ]
    for key in (
        "records_total",
        "records_evaluated",
        "records_excluded_by_filter",
        "sv_count",
        "median_abs_size_bp",
    ):
        value = payload.get(key, metrics.get(key))
        lines.append(f"| {key} | {'NA' if value is None else value} |")
    lines.extend(["", "## By SV type", "", "| SV type | Count |", "| --- | --- |"])
    for svtype in SV_TYPES:
        lines.append(f"| {svtype} | {payload['by_type'].get(svtype, 0)} |")
    lines.extend(["", "## By size bin", "", "| Size bin | Count |", "| --- | --- |"])
    for label in SIZE_BINS:
        lines.append(f"| {label} | {payload['by_size_bin'].get(label, 0)} |")
    lines.extend(
        [
            "",
            "## Samples",
            "",
            "| Sample | Called | Het | Hom-alt | Other-alt | Hom-ref | Missing |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for sample, stats in payload["samples"].items():
        lines.append(
            f"| {sample} | {stats['called']} | {stats['het']} | {stats['hom_alt']} | "
            f"{stats['other_alt']} | {stats['hom_ref']} | {stats['missing']} |"
        )
    if payload["notes"]:
        lines.extend(["", "## Notes", ""])
        lines.extend(f"- {note}" for note in payload["notes"])
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    prefix = derive_prefix(args.vcf, args.prefix)
    type_counts: Counter[str] = Counter()
    filter_counts: Counter[str] = Counter()
    size_counts: Counter[str] = Counter()
    sample_counts: dict[str, Counter[str]] = defaultdict(Counter)
    sizes: list[int] = []
    records_total = 0
    records_evaluated = 0
    records_excluded = 0
    sv_count = 0

    with VCFReader(args.vcf) as reader:
        for sample in reader.samples:
            sample_counts[sample]
        for record in reader:
            records_total += 1
            filter_val = (record["filter"] or ".").strip() or "."
            filter_counts[filter_val] += 1
            if not args.include_filtered and filter_val not in {"PASS", "."}:
                records_excluded += 1
                continue
            records_evaluated += 1

            info = record["info"]
            alts = [alt for alt in record["alt"].split(",") if alt] or [""]
            for alt_index, alt in enumerate(alts, start=1):
                sv_count += 1
                svtype = derive_sv_type(info, record["ref"], alt)
                type_counts[svtype] += 1
                size = derive_abs_size(info, svtype, record["pos"], record["ref"], alt)
                size_counts[size_bin(size)] += 1
                if size is not None:
                    sizes.append(size)
                for sample in reader.samples:
                    parsed = parse_sample_field(
                        record["sample_fields"].get(sample, "."),
                        record["format"],
                    )
                    alleles = parsed["alleles"]
                    if not alleles or all(allele is None for allele in alleles):
                        state = "missing"
                    else:
                        called = [allele for allele in alleles if allele is not None]
                        carries_alt = alt_index in called
                        if not carries_alt:
                            state = "hom_ref"
                        elif len(called) == 2 and called.count(alt_index) == 1 and 0 in called:
                            state = "het"
                        elif called.count(alt_index) == len(called):
                            state = "hom_alt"
                        else:
                            state = "other_alt"
                    sample_counts[sample]["called"] += 0 if state == "missing" else 1
                    sample_counts[sample][state] += 1

    by_type = {svtype: type_counts.get(svtype, 0) for svtype in SV_TYPES}
    by_size_bin = {label: size_counts.get(label, 0) for label in SIZE_BINS}
    metrics = {
        "sv_count": sv_count,
        "median_abs_size_bp": round(statistics.median(sizes), 3) if sizes else None,
    }
    notes: list[str] = []
    if records_evaluated == 0:
        notes.append("No SV records passed the filter policy; check the input VCF and FILTER values.")
    if by_type["BND"]:
        notes.append("BND (breakend) records have no span length and are counted as unknown size.")
    sample_keys = ("called", "het", "hom_alt", "other_alt", "hom_ref", "missing")
    samples = {
        sample: {key: counts.get(key, 0) for key in sample_keys} for sample, counts in sample_counts.items()
    }
    payload = {
        "prefix": prefix,
        "vcf": os.path.abspath(args.vcf),
        "filter_policy": "all_records" if args.include_filtered else "PASS_only",
        "records_total": records_total,
        "records_evaluated": records_evaluated,
        "records_excluded_by_filter": records_excluded,
        "metrics": metrics,
        "by_type": by_type,
        "by_size_bin": by_size_bin,
        "by_filter": dict(sorted(filter_counts.items())),
        "samples": samples,
        "notes": notes,
    }

    os.makedirs(args.outdir, exist_ok=True)
    json_path = os.path.join(args.outdir, f"{prefix}.sv_qc.json")
    md_path = os.path.join(args.outdir, f"{prefix}.sv_qc.md")
    write_json(json_path, payload)
    with open(md_path, "wt", encoding="utf-8", newline="\n") as handle:
        handle.write(render_markdown(prefix, payload))
    print(f"Wrote {json_path} and {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

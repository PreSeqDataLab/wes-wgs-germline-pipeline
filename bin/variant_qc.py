#!/usr/bin/env python3
"""Compute lightweight variant-calling QC metrics from a VCF file.

Metrics include Ti/Tv ratio, SNV/indel/MNV/symbolic counts, per-sample
heterozygous/homozygous-alternate counts, and novel-variant proportion when
dbSNP/Existing_variation or population-frequency annotations are available.
By default only PASS (or ``.``) records are evaluated; use
``--include-filtered`` to include FILTER-tagged records as well.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import (  # noqa: E402
    VCFReader,
    parse_csq_entries,
    parse_sample_field,
    select_vep_entry,
    worst_consequence,
    write_json,
)

BASES = {"A", "C", "G", "T"}
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
KNOWN_CSQ_KEYS = {"af", "max_af", "clin_sig", "clinvar_clnsig", "clinvar_sig", "clnsig"}
KNOWN_INFO_KEYS = {"max_af", "clinvar_clnsig", "clinvar_sig", "clnsig"}
KNOWN_INFO_PREFIXES = ("gnomad", "exac")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="Input VCF (.vcf or .vcf.gz).")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="", help="Output prefix (default: VCF basename).")
    parser.add_argument(
        "--include-filtered",
        action="store_true",
        help="Evaluate records with non-PASS FILTER values (default: PASS or '.' only).",
    )
    return parser.parse_args(argv)


def _meaningful(value: Any) -> bool:
    if value is None or value is True:
        return False
    text = str(value).strip()
    return text not in {"", ".", "-", "NA", "N/A"}


def _is_known_key(key: str, *, from_csq: bool) -> bool:
    key_l = key.lower()
    if from_csq:
        if key_l in KNOWN_CSQ_KEYS:
            return True
        return key_l.startswith(KNOWN_INFO_PREFIXES) and key_l.endswith("_af")
    if key_l in KNOWN_INFO_KEYS:
        return True
    return key_l.startswith(KNOWN_INFO_PREFIXES) and key_l.endswith("_af")


def known_status(info: dict[str, str | bool], csq_entry: dict[str, str], record_id: str) -> bool:
    """Return True if a variant has dbSNP/frequency/ClinVar evidence."""
    if _meaningful(record_id):
        return True
    if _meaningful(csq_entry.get("Existing_variation")):
        return True
    for key, value in csq_entry.items():
        if _is_known_key(key, from_csq=True) and _meaningful(value):
            return True
    for key, value in info.items():
        if _is_known_key(key, from_csq=False) and _meaningful(value):
            return True
    return False


def header_has_known_source(meta_lines: list[str]) -> bool:
    tokens = (
        "existing_variation",
        "gnomad",
        "exac_af",
        "max_af",
        "clinvar",
        "clin_sig",
        "clnsig",
    )
    return any(any(token in line.lower() for token in tokens) for line in meta_lines)


def classify_alt(ref: str, alt: str) -> tuple[str, str | None]:
    r = ref.upper()
    a = alt.upper()
    if not a or a == "*" or a.startswith("<") or a.endswith(">") or "[" in a or "]" in a:
        return ("symbolic", None) if (a.startswith("<") or a == "*" or "[" in a or "]" in a) else ("other", None)
    if len(r) == 1 and len(a) == 1 and r in BASES and a in BASES:
        if r == a:
            return ("other", None)
        return ("snv", "transition" if (r, a) in TRANSITIONS else "transversion")
    if len(r) == len(a) and len(r) > 1 and all(base in BASES for base in r + a):
        return ("mnv", None)
    if len(r) != len(a) and all(base in BASES for base in r + a):
        return ("indel", None)
    return ("other", None)


def derive_prefix(vcf: str, requested: str) -> str:
    if requested:
        return requested
    name = os.path.basename(vcf)
    for suffix in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf.gz", ".bcf"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def sample_record_counts(counts: Counter[str], format_fields: list[str], sample_field: str) -> None:
    parsed = parse_sample_field(sample_field, format_fields)
    alleles = parsed["alleles"]
    called = [allele for allele in alleles if allele is not None]
    if not alleles or not called:
        counts["missing"] += 1
        return
    counts["called"] += 1
    if len(called) < len(alleles):
        counts["partial_missing"] += 1
    if all(allele == 0 for allele in called):
        counts["hom_ref"] += 1
        return
    alt_alleles = [allele for allele in called if allele > 0]
    if len(called) == 1:
        counts["hemi_alt"] += 1
    elif len(alt_alleles) == len(called) and len(set(alt_alleles)) == 1:
        counts["hom_alt"] += 1
    else:
        counts["het"] += 1


def render_markdown(prefix: str, payload: dict[str, Any]) -> str:
    metrics = payload["metrics"]
    lines = [
        f"# Variant QC: {prefix}",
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
        "alt_alleles_evaluated",
        "snv_count",
        "transition_count",
        "transversion_count",
        "ti_tv_ratio",
        "indel_count",
        "mnv_count",
        "symbolic_count",
        "novel_count",
        "novel_proportion",
    ):
        value = metrics.get(key)
        lines.append(f"| {key} | {'NA' if value is None else value} |")
    lines.extend(["", "## Samples", "", "| Sample | Het | Hom-alt | Hemi-alt | Hom-ref | Missing | Het/Hom |", "| --- | --- | --- | --- | --- | --- | --- |"])
    for sample, stats in payload["samples"].items():
        lines.append(
            f"| {sample} | {stats['het']} | {stats['hom_alt']} | {stats['hemi_alt']} | "
            f"{stats['hom_ref']} | {stats['missing']} | {'NA' if stats['het_hom_ratio'] is None else stats['het_hom_ratio']} |"
        )
    if payload["by_consequence"]:
        lines.extend(["", "## By consequence", "", "| Consequence | Total | Known | Novel | Novel proportion |", "| --- | --- | --- | --- | --- |"])
        for term, stats in payload["by_consequence"].items():
            lines.append(
                f"| {term} | {stats['total']} | {'NA' if stats['known'] is None else stats['known']} | "
                f"{'NA' if stats['novel'] is None else stats['novel']} | "
                f"{'NA' if stats['novel_proportion'] is None else stats['novel_proportion']} |"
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
    consequence_counts: dict[str, Counter[str]] = defaultdict(Counter)
    sample_counts: dict[str, Counter[str]] = defaultdict(Counter)
    known_flags: list[bool] = []

    records_total = 0
    records_evaluated = 0
    records_excluded = 0
    alt_alleles_evaluated = 0
    saw_non_dot_id = False
    saw_known_value = False

    with VCFReader(args.vcf) as reader:
        header_source = header_has_known_source(reader.meta_lines)
        for sample in reader.samples:
            sample_counts[sample]  # initialize each sample counter
        for record in reader:
            records_total += 1
            filter_val = (record["filter"] or ".").strip() or "."
            filter_counts[filter_val] += 1
            if _meaningful(record["id"]):
                saw_non_dot_id = True
            if not args.include_filtered and filter_val not in {"PASS", "."}:
                records_excluded += 1
                continue
            records_evaluated += 1

            info = record["info"]
            csq_raw = info.get("CSQ")
            csq_entries = []
            if isinstance(csq_raw, str) and csq_raw:
                csq_entries = parse_csq_entries(csq_raw, reader.csq_fields)
            alts = [alt for alt in record["alt"].split(",") if alt]
            for alt in alts:
                alt_alleles_evaluated += 1
                kind, subtype = classify_alt(record["ref"], alt)
                type_counts[kind] += 1
                if kind == "snv" and subtype:
                    type_counts[subtype] += 1

                entry = select_vep_entry(csq_entries, alt)
                is_known = known_status(info, entry, record["id"])
                known_flags.append(is_known)
                if is_known:
                    saw_known_value = True

                raw_consequence = ""
                if entry:
                    raw_consequence = entry.get("Consequence", "")
                if not raw_consequence:
                    raw_consequence = str(info.get("CONSEQUENCE", "") or info.get("VEP_CONSEQUENCE", "") or "")
                if raw_consequence:
                    term, _class, _impact = worst_consequence(raw_consequence)
                    if term:
                        consequence_counts[term]["total"] += 1
                        if is_known:
                            consequence_counts[term]["known"] += 1

            for sample in reader.samples:
                sample_record_counts(
                    sample_counts[sample],
                    record["format"],
                    record["sample_fields"].get(sample, "."),
                )

    known_available = header_source or saw_non_dot_id or saw_known_value
    if known_flags and known_available:
        known_count: int | None = sum(1 for flag in known_flags if flag)
        novel_count: int | None = len(known_flags) - known_count
        novel_proportion: float | None = round(novel_count / len(known_flags), 6)
    else:
        known_count = None
        novel_count = None
        novel_proportion = None

    transitions = type_counts["transition"]
    transversions = type_counts["transversion"]
    ti_tv = round(transitions / transversions, 6) if transversions > 0 else None

    samples: dict[str, dict[str, Any]] = {}
    for sample in sorted(sample_counts):
        counts = sample_counts[sample]
        het = counts["het"]
        hom_alt = counts["hom_alt"]
        samples[sample] = {
            "called": counts["called"],
            "missing": counts["missing"],
            "partial_missing": counts["partial_missing"],
            "hom_ref": counts["hom_ref"],
            "het": het,
            "hom_alt": hom_alt,
            "hemi_alt": counts["hemi_alt"],
            "het_hom_ratio": round(het / hom_alt, 6) if hom_alt > 0 else None,
        }

    by_consequence: dict[str, dict[str, Any]] = {}
    for term in sorted(consequence_counts):
        counts = consequence_counts[term]
        total = counts["total"]
        known = counts["known"]
        novel = total - known
        by_consequence[term] = {
            "total": total,
            "known": known if known_available else None,
            "novel": novel if known_available else None,
            "novel_proportion": round(novel / total, 6) if known_available and total > 0 else None,
        }

    notes: list[str] = []
    if not known_available:
        notes.append(
            "No rsID/Existing_variation or population-frequency annotations were found; "
            "novel-variant proportion was not computed."
        )
    if records_total == 0:
        notes.append("Input VCF contained no data records.")

    payload = {
        "schema_version": "1.0",
        "vcf": os.path.basename(args.vcf),
        "filter_policy": "all_records" if args.include_filtered else "PASS_only",
        "filter_status_counts": dict(sorted(filter_counts.items())),
        "known_annotation_available": known_available,
        "metrics": {
            "records_total": records_total,
            "records_evaluated": records_evaluated,
            "records_excluded_by_filter": records_excluded,
            "alt_alleles_evaluated": alt_alleles_evaluated,
            "snv_count": type_counts["snv"],
            "transition_count": transitions,
            "transversion_count": transversions,
            "ti_tv_ratio": ti_tv,
            "indel_count": type_counts["indel"],
            "mnv_count": type_counts["mnv"],
            "symbolic_count": type_counts["symbolic"],
            "other_count": type_counts["other"],
            "known_count": known_count,
            "novel_count": novel_count,
            "novel_proportion": novel_proportion,
        },
        "samples": samples,
        "by_consequence": by_consequence,
        "notes": notes,
    }

    os.makedirs(args.outdir, exist_ok=True)
    json_path = os.path.join(args.outdir, f"{prefix}.variant_qc.json")
    md_path = os.path.join(args.outdir, f"{prefix}.variant_qc.md")
    write_json(json_path, payload)
    with open(md_path, "wt", encoding="utf-8") as handle:
        handle.write(render_markdown(prefix, payload))

    print(
        f"Variant QC: {records_evaluated} evaluated record(s), "
        f"Ti/Tv={'NA' if ti_tv is None else ti_tv}, "
        f"novel_proportion={'NA' if novel_proportion is None else novel_proportion}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

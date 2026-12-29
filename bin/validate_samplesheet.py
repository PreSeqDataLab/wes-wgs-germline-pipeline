#!/usr/bin/env python3
"""Validate and normalise a WES/WGS germline samplesheet.

Writes a canonical samplesheet, a family PED file and a JSON validation
summary. Exits non-zero with a readable report when validation fails.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import write_json  # noqa: E402

SAMPLE_RE = re.compile(r"^[A-Za-z0-9_.-]+$")
FASTQ_RE = re.compile(r"\.(f|fast)q(\.gz)?$", re.IGNORECASE)

REQUIRED_COLUMNS = ["sample", "fastq_1", "fastq_2", "assay", "sex", "status"]
OPTIONAL_COLUMNS = ["family_id", "mother_id", "father_id", "panel", "phenotype"]
CANONICAL_COLUMNS = REQUIRED_COLUMNS + ["family_id", "mother_id", "father_id"]

SEX_ALIASES = {
    "xx": "XX",
    "female": "XX",
    "f": "XX",
    "2": "XX",
    "xy": "XY",
    "male": "XY",
    "m": "XY",
    "1": "XY",
    "na": "NA",
    "unknown": "NA",
    "0": "NA",
    "": "NA",
}

STATUS_ALIASES = {
    "affected": "affected",
    "case": "affected",
    "proband": "affected",
    "1": "affected",
    "2": "affected",
    "unaffected": "unaffected",
    "control": "unaffected",
    "0": "unaffected",
    "unknown": "unknown",
    "na": "unknown",
    "": "unknown",
}


def normalized_value(raw: str | None, aliases: dict[str, str]) -> str | None:
    key = (raw or "").strip().lower()
    return aliases.get(key)


def check_fastq_header(path: str) -> tuple[str | None, list[str]]:
    """Quickly inspect the first FASTQ record (header, '+' line, quality length).

    Returns (normalised read ID, error messages). Only the first record is read so
    validation stays cheap on multi-GB FASTQ files.
    """
    errors: list[str] = []
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="ascii", errors="replace") as handle:
            lines = [handle.readline().rstrip("\r\n") for _ in range(4)]
    except (OSError, EOFError) as exc:
        return None, [f"cannot read FASTQ: {exc}"]
    if len(lines) < 4 or any(not line for line in lines):
        return None, ["FASTQ first record is incomplete"]
    header, seq, plus, qual = lines
    if not header.startswith("@"):
        errors.append("first FASTQ header does not start with '@'")
    if not plus.startswith("+"):
        errors.append("third FASTQ line does not start with '+'")
    if len(seq) != len(qual):
        errors.append(f"sequence length ({len(seq)}) != quality length ({len(qual)})")
    elif any(ord(char) < 33 or ord(char) > 126 for char in qual):
        errors.append("quality characters outside printable Phred+33 range (ASCII 33-126)")
    read_id = header[1:].split()[0] if header.startswith("@") else ""
    for suffix in ("/1", "/2"):
        if read_id.endswith(suffix):
            read_id = read_id[: -len(suffix)]
            break
    return (read_id or None), errors


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input samplesheet CSV/TSV.")
    parser.add_argument("--outdir", required=True, help="Directory for outputs.")
    parser.add_argument("--assay", choices=["wes", "wgs"], help="Expected assay for the run.")
    parser.add_argument("--target-bed", default="", help="Target BED for WES runs.")
    parser.add_argument(
        "--check-files",
        action="store_true",
        help="Check that FASTQ and target BED paths exist on disk.",
    )
    return parser.parse_args(argv)


def resolve_input_path(path: str, base_dir: str) -> str:
    """Resolve a relative path against the samplesheet directory, falling back to cwd."""
    if os.path.isabs(path):
        return path
    candidate = os.path.join(base_dir, path)
    if os.path.exists(candidate):
        return os.path.abspath(candidate)
    return os.path.abspath(path)


def detect_delimiter(path: str) -> str:
    with open(path, "rt", encoding="utf-8") as handle:
        first = handle.readline()
    return "\t" if "\t" in first else ","


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    errors: list[str] = []
    warnings: list[str] = []
    rows: list[dict[str, str]] = []

    samplesheet_dir = os.path.dirname(os.path.realpath(args.input))
    if not os.path.exists(args.input):
        errors.append(f"samplesheet not found: {args.input}")
    else:
        delimiter = detect_delimiter(args.input)
        with open(args.input, "rt", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            fieldnames = [f.strip() for f in (reader.fieldnames or [])]
            missing = [col for col in REQUIRED_COLUMNS if col not in fieldnames]
            if missing:
                errors.append("samplesheet is missing required column(s): " + ", ".join(missing))
            for line_no, raw in enumerate(reader, start=2):
                row = {(k or "").strip(): (v or "").strip() for k, v in raw.items()}
                row["_line"] = str(line_no)
                rows.append(row)

    if not rows and not errors:
        errors.append("samplesheet contains no sample rows")

    # Expected assay validation.
    if args.assay:
        if args.target_bed and args.assay != "wes":
            warnings.append("--target-bed supplied for a WGS run; it will be used only for optional target QC")
        if args.assay == "wes" and not args.target_bed:
            errors.append("WES requires --target-bed (target capture intervals)")
        if args.assay == "wes" and args.target_bed and args.check_files and not os.path.exists(args.target_bed):
            errors.append(f"target BED not found: {args.target_bed}")

    samples: dict[str, dict[str, str]] = {}
    assays: Counter[str] = Counter()
    for row in rows:
        line = row.get("_line", "?")
        sample = row.get("sample", "")
        if not SAMPLE_RE.match(sample):
            errors.append(f"line {line}: invalid sample ID '{sample}' (allowed: letters, digits, _ . -)")
            continue
        if sample in samples:
            errors.append(f"line {line}: duplicate sample ID '{sample}'")
            continue

        assay = row.get("assay", "").lower()
        if assay not in {"wes", "wgs"}:
            errors.append(f"line {line} ({sample}): assay must be 'wes' or 'wgs', got '{row.get('assay', '')}'")
            continue
        assays[assay] += 1
        row["assay"] = assay

        sex = normalized_value(row.get("sex"), SEX_ALIASES)
        if sex is None:
            errors.append(f"line {line} ({sample}): invalid sex '{row.get('sex', '')}' (expected XX/XY/NA)")
            sex = "NA"
        row["sex"] = sex

        status = normalized_value(row.get("status"), STATUS_ALIASES)
        if status is None:
            errors.append(f"line {line} ({sample}): invalid status '{row.get('status', '')}' (expected affected/unaffected/unknown)")
            status = "unknown"
        row["status"] = status

        fastq_1 = row.get("fastq_1", "")
        fastq_2 = row.get("fastq_2", "")
        if fastq_1:
            fastq_1 = resolve_input_path(fastq_1, samplesheet_dir)
        if fastq_2:
            fastq_2 = resolve_input_path(fastq_2, samplesheet_dir)
        if not fastq_1 or not fastq_2:
            errors.append(f"line {line} ({sample}): both fastq_1 and fastq_2 are required (paired-end)")
        else:
            read_ids: dict[str, str] = {}
            for label, fq in (("fastq_1", fastq_1), ("fastq_2", fastq_2)):
                if not FASTQ_RE.search(fq):
                    errors.append(f"line {line} ({sample}): {label} must end in .fastq.gz or .fq.gz: '{fq}'")
                if args.check_files:
                    if not os.path.exists(fq):
                        errors.append(f"line {line} ({sample}): {label} not found: {fq}")
                    else:
                        read_id, fastq_errors = check_fastq_header(fq)
                        for message in fastq_errors:
                            errors.append(f"line {line} ({sample}): {label}: {message}")
                        if read_id:
                            read_ids[label] = read_id
            if fastq_1 == fastq_2:
                errors.append(f"line {line} ({sample}): fastq_1 and fastq_2 are identical")
            if len(read_ids) == 2 and read_ids["fastq_1"] != read_ids["fastq_2"]:
                warnings.append(
                    f"line {line} ({sample}): first read IDs differ between fastq_1 and fastq_2 "
                    f"({read_ids['fastq_1']} vs {read_ids['fastq_2']}); confirm paired files match"
                )
        # Emit absolute FASTQ paths so Nextflow can stage them regardless of
        # the task working directory.
        if fastq_1:
            row["fastq_1"] = os.path.abspath(fastq_1)
        if fastq_2:
            row["fastq_2"] = os.path.abspath(fastq_2)

        family_id = row.get("family_id", "").strip()
        mother_id = row.get("mother_id", "").strip()
        father_id = row.get("father_id", "").strip()
        if (mother_id or father_id) and not family_id:
            errors.append(f"line {line} ({sample}): family_id is required when parents are specified")
        if not family_id:
            family_id = sample
            if not mother_id and not father_id:
                warnings.append(f"line {line} ({sample}): no family_id/parents supplied; treating as singleton")
        row["family_id"] = family_id
        row["mother_id"] = mother_id
        row["father_id"] = father_id
        samples[sample] = row

    if len(assays) > 1:
        errors.append(
            "mixed assays in one run are not supported: "
            + ", ".join(f"{assay}={count}" for assay, count in sorted(assays.items()))
        )
    if args.assay and assays and args.assay not in assays:
        errors.append(
            f"run assay is --assay {args.assay} but samplesheet contains "
            + ", ".join(sorted(assays))
        )

    # Family / pedigree consistency.
    for sample, row in samples.items():
        family_id = row["family_id"]
        for parent_col, expected_sex in (("mother_id", "XX"), ("father_id", "XY")):
            parent = row[parent_col]
            if not parent:
                continue
            if parent == sample:
                errors.append(f"{sample}: {parent_col} cannot reference itself")
                continue
            if parent not in samples:
                errors.append(f"{sample}: {parent_col} '{parent}' is not present in samplesheet")
                continue
            parent_row = samples[parent]
            if parent_row["family_id"] != family_id:
                errors.append(
                    f"{sample}: {parent_col} '{parent}' belongs to family '{parent_row['family_id']}', "
                    f"expected '{family_id}'"
                )
            if parent_row["sex"] not in {"XX", "XY", "NA"}:
                errors.append(f"parent '{parent}' has invalid sex '{parent_row['sex']}'")
            elif parent_row["sex"] != expected_sex and parent_row["sex"] != "NA":
                errors.append(
                    f"{sample}: {parent_col} '{parent}' has sex {parent_row['sex']}, expected {expected_sex}"
                )
            if parent_row["status"] == "affected":
                warnings.append(
                    f"{sample}: {parent_col} '{parent}' is marked affected; confirm inheritance model"
                )

    # Cycle detection in parent links.
    for sample in samples:
        seen: set[str] = set()
        current = sample
        while current:
            if current in seen:
                errors.append(f"pedigree cycle detected involving '{current}'")
                break
            seen.add(current)
            row = samples.get(current)
            if not row:
                break
            parents = [p for p in (row["mother_id"], row["father_id"]) if p]
            if len(parents) == 2:
                # Follow both by checking each path separately below.
                pass
            current = parents[0] if parents else ""
        for parent_col in ("mother_id", "father_id"):
            path: set[str] = set()
            current = sample
            while current:
                if current in path:
                    errors.append(f"pedigree cycle detected via {parent_col} starting at '{sample}'")
                    break
                path.add(current)
                row = samples.get(current)
                if not row:
                    break
                current = row[parent_col]

    # Family-level warnings.
    families: dict[str, list[str]] = {}
    for sample, row in samples.items():
        families.setdefault(row["family_id"], []).append(sample)
    for family_id, members in families.items():
        affected = [s for s in members if samples[s]["status"] == "affected"]
        if not affected:
            warnings.append(f"family '{family_id}' has no samples marked affected")

    if errors:
        payload = {"ok": False, "errors": errors, "warnings": warnings}
        os.makedirs(args.outdir, exist_ok=True)
        with open(os.path.join(args.outdir, "validation_summary.json"), "wt", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2)
            handle.write("\n")
        print("SAMPLESHEET VALIDATION FAILED", file=sys.stderr)
        for err in errors:
            print(f"  ERROR: {err}", file=sys.stderr)
        for warn in warnings:
            print(f"  WARN:  {warn}", file=sys.stderr)
        return 1

    os.makedirs(args.outdir, exist_ok=True)
    # Canonical samplesheet: required + canonical family columns + preserved extras.
    extra_columns = [c for c in (rows[0].keys() if rows else []) if c not in CANONICAL_COLUMNS + ["_line"]]
    out_columns = CANONICAL_COLUMNS + extra_columns
    out_rows: list[dict[str, str]] = []
    for sample in sorted(samples):
        row = samples[sample]
        out_rows.append({col: row.get(col, "") for col in out_columns})
    validated_path = os.path.join(args.outdir, "validated_samplesheet.csv")
    with open(validated_path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=out_columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    # PED output.
    ped_path = os.path.join(args.outdir, "family.ped")
    with open(ped_path, "wt", encoding="utf-8") as handle:
        handle.write("#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\n")
        for sample in sorted(samples, key=lambda s: (samples[s]["family_id"], s)):
            row = samples[sample]
            sex_code = {"XX": "2", "XY": "1", "NA": "0"}[row["sex"]]
            pheno_code = {"affected": "2", "unaffected": "1", "unknown": "0"}[row["status"]]
            handle.write(
                "\t".join(
                    [
                        row["family_id"],
                        sample,
                        row["father_id"] or "0",
                        row["mother_id"] or "0",
                        sex_code,
                        pheno_code,
                    ]
                )
                + "\n"
            )

    summary = {
        "ok": True,
        "n_samples": len(samples),
        "n_families": len(families),
        "assays": sorted(assays),
        "assay_requested": args.assay,
        "target_bed": args.target_bed,
        "samples_by_family": {fam: sorted(members) for fam, members in sorted(families.items())},
        "warnings": warnings,
        "outputs": {
            "validated_samplesheet": validated_path,
            "ped": ped_path,
        },
    }
    write_json(os.path.join(args.outdir, "validation_summary.json"), summary)
    print(
        f"Validated {len(samples)} sample(s) in {len(families)} family/families "
        f"[assay: {', '.join(sorted(assays))}]"
    )
    for warn in warnings:
        print(f"  WARN: {warn}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

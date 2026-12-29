#!/usr/bin/env python3
"""Write a whole-genome BED (chrom, 0, length) from a FASTA .fai index."""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))


def is_primary_contig(chrom: str) -> bool:
    """Return True for canonical GRCh37/38 primary chromosomes only."""
    name = chrom[3:] if chrom.lower().startswith("chr") else chrom
    name = name.upper()
    if name in {"X", "Y", "M", "MT"}:
        return True
    return name.isdigit() and 1 <= int(name) <= 22


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fai", required=True)
    parser.add_argument("--out", default="genome.bed")
    parser.add_argument("--exclude", default="", help="Comma-separated contigs to exclude.")
    parser.add_argument(
        "--all-contigs",
        action="store_true",
        help="Include alt/decoy/unplaced contigs as well (default: primary chromosomes only).",
    )
    args = parser.parse_args(argv)
    excluded = {x.strip() for x in args.exclude.split(",") if x.strip()}
    count = 0
    with open(args.fai, "rt", encoding="utf-8") as handle, open(args.out, "wt", encoding="utf-8") as out:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            chrom, length = parts[0], parts[1]
            if chrom in excluded:
                continue
            if not args.all_contigs and not is_primary_contig(chrom):
                continue
            out.write(f"{chrom}\t0\t{length}\n")
            count += 1
    print(f"Wrote {count} contig interval(s) to {args.out}")
    return 0 if count else 1


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Apply a transparent, simplified ACMG/AMP-style evidence classification.

Input is the TSV produced by ``family_inheritance_filter.py``. The classifier
implements a documented subset of the 2015 Richards et al. combining rules
using only evidence that is derivable from the available annotations:

* PVS1  - LoF in a gene annotated as LoF-intolerant (``--constraint``/``--lof-genes``)
* PS2   - de novo with ``--confirmed-parentage``; otherwise de novo is PM6
* PM2   - absent/very rare in gnomAD (AF <= 0.0001 or AF unavailable)
* PP3   - REVEL >= 0.7 (or CADD >= 25 when REVEL is unavailable)
* PP1   - segregation in a family with >= 2 affected samples (supporting)
* BA1 / BS1 - population frequency > 5% / > 1% (standalone/strong benign)
* BP4   - REVEL <= 0.15 (or CADD <= 15 when REVEL is unavailable)

ClinVar classifications are reported alongside the evidence but are NOT
converted into an ACMG code or used to force a class. This script is a
research/education prioritisation aid, not a clinical classification.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import parse_float, write_json, write_tsv  # noqa: E402

NEW_COLUMNS = [
    "ACMG_CLASS",
    "ACMG_SCORE",
    "ACMG_EVIDENCE",
    "ACMG_RULE",
    "ACMG_NOTES",
    "PRIORITY_RANK",
]

CLASS_ORDER = {
    "Pathogenic": 0,
    "Likely Pathogenic": 1,
    "Uncertain significance": 2,
    "Likely Benign": 3,
    "Benign": 4,
}

DISCLAIMER = (
    "Research/educational prioritisation only. This is a simplified, transparent "
    "ACMG/AMP-style heuristic and is NOT a clinical ACMG classification. Clinical "
    "interpretation requires a certified clinical geneticist, phenotype/HPO review, "
    "manual evidence curation, validated assay performance, and orthogonal confirmation."
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", required=True, help="Input clinical candidates TSV.")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="clinical")
    parser.add_argument("--constraint", default="", help="Gene constraint TSV (gene, pli, loeuf, lof_intolerant).")
    parser.add_argument("--lof-genes", default="", help="Plain text list of LoF-intolerant genes (one per line).")
    parser.add_argument(
        "--confirmed-parentage",
        action="store_true",
        help="Treat de novo calls as confirmed parentage (PS2 instead of PM6).",
    )
    return parser.parse_args(argv)


def load_constraint(constraint_path: str, lof_genes_path: str) -> tuple[dict[str, dict[str, Any]], list[str]]:
    genes: dict[str, dict[str, Any]] = {}
    sources: list[str] = []
    if constraint_path:
        with open(constraint_path, "rt", encoding="utf-8") as handle:
            lines = [line.rstrip("\n") for line in handle if line.strip() and not line.startswith("#")]
        if lines:
            delimiter = "\t" if "\t" in lines[0] else ","
            reader = csv.DictReader(lines, delimiter=delimiter)
            for raw in reader:
                row = {(k or "").strip().lower(): (v or "").strip() for k, v in raw.items()}
                gene = row.get("gene") or row.get("symbol") or ""
                if not gene:
                    continue
                pli = parse_float(row.get("pli"))
                loeuf = parse_float(row.get("loeuf"))
                explicit = row.get("lof_intolerant", "").lower() in {"true", "1", "yes", "y"}
                lof_intolerant = explicit or (pli is not None and pli >= 0.9) or (loeuf is not None and loeuf <= 0.35)
                genes[gene.upper()] = {
                    "gene": gene,
                    "pli": pli,
                    "loeuf": loeuf,
                    "lof_intolerant": lof_intolerant,
                }
        sources.append(constraint_path)
    if lof_genes_path:
        with open(lof_genes_path, "rt", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                gene = line.split()[0]
                entry = genes.setdefault(gene.upper(), {"gene": gene, "pli": None, "loeuf": None})
                entry["lof_intolerant"] = True
        sources.append(lof_genes_path)
    return genes, sources


def as_bool(value: Any) -> bool:
    return str(value or "").strip().lower() in {"true", "1", "yes", "y"}


def classify_evidence(
    very_strong: list[str],
    strong: list[str],
    moderate: list[str],
    supporting: list[str],
    benign_strong: list[str],
    benign_supporting: list[str],
    ba1: bool,
) -> tuple[str, str]:
    """Return ``(class, rule)`` using Richards et al. 2015 combining rules."""
    if ba1:
        return "Benign", "BA1 (standalone benign)"
    if len(benign_strong) >= 2:
        return "Benign", ">=2 strong benign criteria"
    if (len(benign_strong) >= 1 and len(benign_supporting) >= 1) or len(benign_supporting) >= 2:
        return "Likely Benign", "benign combination rule"

    vs, s, m, p = len(very_strong), len(strong), len(moderate), len(supporting)

    pathogenic_rules = [
        (vs >= 1 and s >= 1, "Pathogenic: >=1 very strong + >=1 strong"),
        (vs >= 1 and m >= 2, "Pathogenic: >=1 very strong + >=2 moderate"),
        (vs >= 1 and m >= 1 and p >= 1, "Pathogenic: >=1 very strong + 1 moderate + 1 supporting"),
        (vs >= 1 and p >= 2, "Pathogenic: >=1 very strong + >=2 supporting"),
        (s >= 2, "Pathogenic: >=2 strong"),
        (s >= 1 and m >= 3, "Pathogenic: 1 strong + >=3 moderate"),
        (s >= 1 and m >= 2 and p >= 2, "Pathogenic: 1 strong + 2 moderate + >=2 supporting"),
        (s >= 1 and m >= 1 and p >= 4, "Pathogenic: 1 strong + 1 moderate + >=4 supporting"),
    ]
    for condition, rule in pathogenic_rules:
        if condition:
            return "Pathogenic", rule

    likely_pathogenic_rules = [
        (vs >= 1 and m >= 1, "Likely Pathogenic: 1 very strong + 1 moderate"),
        (s >= 1 and 1 <= m <= 2, "Likely Pathogenic: 1 strong + 1-2 moderate"),
        (s >= 1 and p >= 2, "Likely Pathogenic: 1 strong + >=2 supporting"),
        (m >= 3, "Likely Pathogenic: >=3 moderate"),
        (m >= 2 and p >= 2, "Likely Pathogenic: 2 moderate + >=2 supporting"),
        (m >= 1 and p >= 4, "Likely Pathogenic: 1 moderate + >=4 supporting"),
    ]
    for condition, rule in likely_pathogenic_rules:
        if condition:
            return "Likely Pathogenic", rule

    return "Uncertain significance", "criteria not sufficient for Likely Pathogenic"


def classify_row(row: dict[str, str], constraint: dict[str, dict[str, Any]], confirmed_parentage: bool) -> tuple[dict[str, str], float]:
    gene = (row.get("GENE") or "").strip()
    gene_key = gene.upper()
    gene_info = constraint.get(gene_key, {})
    consequence_class = (row.get("CONSEQUENCE_CLASS") or "").strip()
    inheritance_class = (row.get("INHERITANCE_CLASS") or "").strip()
    seg_support = as_bool(row.get("SEGREGATION_SUPPORT"))
    de_novo = as_bool(row.get("DE_NOVO"))
    if not de_novo:
        de_novo = inheritance_class in {"de_novo", "de_novo_homozygous", "x_linked_de_novo", "y_linked_de_novo"}
    family_affected = parse_float(row.get("FAMILY_AFFECTED_COUNT")) or 0
    af = parse_float(row.get("GNOMAD_AF"))
    cadd = parse_float(row.get("CADD_PHRED"))
    revel = parse_float(row.get("REVEL"))
    clinvar_class = (row.get("CLINVAR_CLASS") or "").strip()
    clinvar_sig = (row.get("CLINVAR_SIG") or "").strip()

    very_strong: list[str] = []
    strong: list[str] = []
    moderate: list[str] = []
    supporting: list[str] = []
    benign_strong: list[str] = []
    benign_supporting: list[str] = []
    notes: list[str] = []

    # PVS1 only when the gene's LoF mechanism is supported by supplied constraint.
    if consequence_class == "LoF":
        if gene_info.get("lof_intolerant"):
            very_strong.append("PVS1")
        elif constraint:
            notes.append("PVS1 not applied: gene not annotated as LoF-intolerant")
        else:
            notes.append("PVS1 not applied: no gene constraint information supplied")

    if de_novo:
        if confirmed_parentage:
            strong.append("PS2")
        else:
            moderate.append("PM6")
            notes.append("de novo without confirmed parentage -> PM6 (use --confirmed-parentage for PS2)")

    if af is None or af <= 0.0001:
        moderate.append("PM2")
        if af is None:
            notes.append("gnomAD AF unavailable; treated as absent/rare for PM2")

    if revel is not None and revel >= 0.7:
        supporting.append("PP3")
    elif revel is None and cadd is not None and cadd >= 25:
        supporting.append("PP3")
        notes.append("PP3 supported by CADD (REVEL unavailable)")
    elif revel is not None and 0.5 <= revel < 0.7 and cadd is not None and cadd >= 25:
        supporting.append("PP3")
        notes.append("PP3 supported by REVEL + CADD")

    if revel is not None and revel <= 0.15:
        benign_supporting.append("BP4")
    elif revel is None and cadd is not None and cadd <= 15:
        benign_supporting.append("BP4")
        notes.append("BP4 supported by CADD (REVEL unavailable)")

    if (
        seg_support
        and not de_novo
        and family_affected >= 2
        and inheritance_class
        in {
            "dominant_inherited_affected_parent",
            "autosomal_recessive_homozygous",
            "compound_het_biparental",
            "x_linked_maternal_carrier",
        }
    ):
        supporting.append("PP1")

    ba1 = False
    if af is not None and af > 0.05:
        ba1 = True
    elif af is not None and af > 0.01:
        benign_strong.append("BS1")

    if clinvar_class in {"pathogenic", "likely_pathogenic"}:
        notes.append(f"ClinVar: {clinvar_sig or clinvar_class} (external evidence; not converted to an ACMG code)")
    elif clinvar_class in {"benign", "likely_benign"}:
        notes.append(f"ClinVar: {clinvar_sig or clinvar_class}")

    if not constraint and consequence_class != "LoF":
        pass

    acmg_class, rule = classify_evidence(
        very_strong, strong, moderate, supporting, benign_strong, benign_supporting, ba1
    )
    evidence_codes = very_strong + strong + moderate + supporting + benign_strong + benign_supporting
    if ba1:
        evidence_codes.append("BA1")

    score = 0.0
    base = {0: 100.0, 1: 80.0, 2: 40.0, 3: 10.0, 4: 0.0}[CLASS_ORDER[acmg_class]]
    score += base
    if clinvar_class in {"pathogenic", "likely_pathogenic"}:
        score += 12.0
    elif clinvar_class in {"benign", "likely_benign"}:
        score -= 10.0
    if de_novo:
        score += 8.0
    if seg_support:
        score += 3.0
    if consequence_class == "LoF":
        score += 4.0
    elif consequence_class == "missense":
        score += 2.0
    if cadd is not None:
        score += min(max(cadd, 0.0), 30.0) / 10.0
    if revel is not None:
        score += max(min(revel, 1.0), 0.0) * 2.0
    if af is not None and af <= 0.0001:
        score += 1.0

    out = dict(row)
    out["ACMG_CLASS"] = acmg_class
    out["ACMG_SCORE"] = f"{score:.1f}"
    out["ACMG_EVIDENCE"] = ",".join(evidence_codes)
    out["ACMG_RULE"] = rule
    out["ACMG_NOTES"] = "; ".join(notes)
    return out, score


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    constraint, constraint_sources = load_constraint(args.constraint, args.lof_genes)

    with open(args.variants, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        input_rows = list(reader)
    if not fieldnames:
        print(f"ERROR: input TSV has no header: {args.variants}", file=sys.stderr)
        return 1

    output_rows: list[tuple[float, dict[str, str]]] = []
    for row in input_rows:
        classified, score = classify_row(row, constraint, args.confirmed_parentage)
        output_rows.append((score, classified))

    output_rows.sort(
        key=lambda item: (
            CLASS_ORDER.get(item[1]["ACMG_CLASS"], 9),
            -item[0],
            item[1].get("GENE", ""),
            item[1].get("CHROM", ""),
            item[1].get("POS", ""),
        )
    )

    out_columns = fieldnames + [c for c in NEW_COLUMNS if c not in fieldnames]
    final_rows: list[dict[str, Any]] = []
    for rank, (_score, row) in enumerate(output_rows, start=1):
        row = dict(row)
        row["PRIORITY_RANK"] = str(rank)
        final_rows.append(row)

    out_tsv = os.path.join(args.outdir, f"{args.prefix}.acmg_variants.tsv")
    write_tsv(out_tsv, final_rows, out_columns)

    counts = Counter(row["ACMG_CLASS"] for row in final_rows)
    evidence_counts = Counter()
    for row in final_rows:
        for code in (row.get("ACMG_EVIDENCE") or "").split(","):
            if code:
                evidence_counts[code] += 1
    summary = {
        "input_variants": args.variants,
        "n_variants": len(final_rows),
        "class_counts": dict(counts),
        "evidence_counts": dict(evidence_counts),
        "constraint_sources": constraint_sources,
        "n_constraint_genes": len(constraint),
        "confirmed_parentage": args.confirmed_parentage,
        "disclaimer": DISCLAIMER,
        "outputs": {"acmg_variants": out_tsv},
    }
    write_json(os.path.join(args.outdir, f"{args.prefix}.acmg_summary.json"), summary)
    print(f"ACMG-style prioritisation: {len(final_rows)} variant(s); classes={dict(counts)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

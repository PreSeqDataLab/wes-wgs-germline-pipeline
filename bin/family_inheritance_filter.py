#!/usr/bin/env python3
"""Filter annotated germline VCF variants and evaluate pedigree segregation.

This is the first clinical-layer stage of the pipeline. It accepts a
multi-sample, VEP/bcftools-annotated VCF (or a simpler INFO-annotated VCF with
``GENE``, ``CONSEQUENCE``, ``GNOMAD_AF``, ``CLINVAR_SIG`` fields) together with
a PED file, keeps rare coding/splice candidates, and assigns an inheritance
class per family (de novo, autosomal recessive homozygous, compound
heterozygous candidate, X-linked, dominant inherited, etc.).

The output is a TSV consumed by ``acmg_classify.py`` and
``clinical_report.py``. It is deliberately transparent and research-oriented;
no variant is silently discarded without being counted in the summary JSON.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict
from typing import Any

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from germline_common import (  # noqa: E402
    CODING_CLASSES,
    VCFReader,
    allele_counts,
    extract_annotation,
    norm_chrom,
    parse_ped,
    parse_sample_field,
    select_vep_entry,
    write_json,
    write_tsv,
)

COLUMNS = [
    "VARIANT_ID",
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "RSID",
    "FILTER",
    "QUAL",
    "GENE",
    "TRANSCRIPT",
    "TRANSCRIPT_BIOTYPE",
    "MANE_SELECT",
    "CONSEQUENCE",
    "CONSEQUENCE_CLASS",
    "CONSEQUENCE_TERMS",
    "IMPACT",
    "HGVSC",
    "HGVSP",
    "GNOMAD_AF",
    "CLINVAR_SIG",
    "CLINVAR_CLASS",
    "CADD_PHRED",
    "REVEL",
    "FAMILY_ID",
    "AFFECTED_SAMPLES",
    "AFFECTED_GENOTYPES",
    "PARENT_GENOTYPES",
    "GENOTYPES",
    "INHERITANCE_CLASS",
    "INHERITANCE_SOURCE",
    "SEGREGATION_SUPPORT",
    "DE_NOVO",
    "DE_NOVO_QUALITY",
    "DE_NOVO_QC_NOTES",
    "RECESSIVE_CANDIDATE",
    "DOMINANT_CANDIDATE",
    "COMPOUND_HET",
    "REQUIRES_PHASE",
    "FAMILY_AFFECTED_COUNT",
    "FLAGS",
    "NOTES",
]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, help="Annotated multi-sample VCF (.vcf or .vcf.gz).")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="clinical")
    parser.add_argument("--ped", default="", help="PED file describing family relationships.")
    parser.add_argument("--panel", default="", help="Optional gene panel (gene list / TSV / BED).")
    parser.add_argument("--max-af", type=float, default=0.01, help="Maximum gnomAD/AF allowed for rare candidates.")
    parser.add_argument("--min-dp", type=int, default=10, help="Minimum read depth in affected samples.")
    parser.add_argument("--min-gq", type=int, default=20, help="Minimum genotype quality in affected samples.")
    parser.add_argument("--min-parent-dp", type=int, default=10, help="Minimum depth in parents for de novo calls.")
    parser.add_argument("--min-parent-gq", type=int, default=20, help="Minimum genotype quality in parents for de novo calls.")
    parser.add_argument("--de-novo-max-dp", type=int, default=120, help="Maximum depth in child/parents for a confident de novo call.")
    parser.add_argument("--de-novo-min-ab", type=float, default=0.3, help="Minimum child ALT allele balance for a de novo call.")
    parser.add_argument("--de-novo-max-ab", type=float, default=0.7, help="Maximum child ALT allele balance for a de novo call.")
    parser.add_argument(
        "--keep-de-novo-failed",
        action="store_true",
        help="Retain de novo candidates that fail the simple DP/GQ/AB/parent-ALT-reads QC filter.",
    )
    parser.add_argument("--min-qual", type=float, default=20.0, help="Minimum variant QUAL.")
    parser.add_argument("--allow-filtered", action="store_true", help="Keep records whose FILTER is not PASS/.")
    parser.add_argument("--keep-synonymous", action="store_true", help="Keep synonymous variants.")
    parser.add_argument("--keep-noncoding", action="store_true", help="Keep intronic/UTR/intergenic variants.")
    parser.add_argument("--keep-symbolic", action="store_true", help="Keep symbolic/SV alleles.")
    return parser.parse_args(argv)


def load_panel(path: str) -> set[str]:
    if not path:
        return set()
    genes: set[str] = set()
    with open(path, "rt", encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if "\t" in line or "," in line:
                sep = "\t" if "\t" in line else ","
                parts = [p.strip() for p in line.split(sep)]
                lower = [p.lower() for p in parts]
                if line_no == 0 and "gene" in lower:
                    idx = lower.index("gene")
                elif line_no == 0 and "symbol" in lower:
                    idx = lower.index("symbol")
                elif len(parts) >= 4:
                    # BED-like: chrom, start, end, gene
                    try:
                        int(parts[1])
                        int(parts[2])
                        idx = 3
                    except ValueError:
                        idx = 0
                else:
                    idx = 0
                token = parts[idx].split(";")[0].strip()
            else:
                token = line.split()[0]
            if token and token.upper() not in {"CHROM", "GENE", "SYMBOL"}:
                genes.add(token.upper())
    return genes


def build_families(ped_path: str, vcf_samples: list[str]) -> tuple[dict[str, dict[str, Any]], list[str]]:
    notes: list[str] = []
    samples_in_vcf = set(vcf_samples)
    families: dict[str, dict[str, Any]] = {}
    if ped_path and os.path.exists(ped_path):
        ped = parse_ped(ped_path)
        for sample in ped["samples"]:
            if sample not in samples_in_vcf:
                notes.append(f"PED sample '{sample}' is not present in VCF")
        for fam_id, members in ped["families"].items():
            members_in_vcf = [s for s in members if s in samples_in_vcf]
            if not members_in_vcf:
                notes.append(f"family '{fam_id}' has no samples present in VCF")
                continue
            affected = [s for s in members_in_vcf if ped["samples"][s]["status"] == "affected"]
            query = affected
            if not affected:
                unknown = [s for s in members_in_vcf if ped["samples"][s]["status"] == "unknown"]
                if unknown:
                    query = unknown
                    notes.append(
                        f"family '{fam_id}' has no affected sample; evaluating unknown-status sample(s) "
                        + ",".join(unknown)
                    )
            families[fam_id] = {
                "family_id": fam_id,
                "members": members_in_vcf,
                "affected": query,
                "ped": ped["samples"],
            }
    else:
        if ped_path:
            notes.append(f"PED file not found: {ped_path}; treating samples as singletons")
        for sample in vcf_samples:
            families[sample] = {
                "family_id": sample,
                "members": [sample],
                "affected": [sample],
                "ped": {
                    sample: {
                        "family_id": sample,
                        "sample": sample,
                        "father": "",
                        "mother": "",
                        "sex": 0,
                        "sex_label": "NA",
                        "phenotype": 2,
                        "status": "affected",
                    }
                },
            }
        notes.append("No PED supplied; all VCF samples treated as affected singletons")
    return families, notes


def fmt_genotype(sample: str, data: dict[str, Any], sample_meta: dict[str, Any]) -> str:
    parts = [sample, data.get("gt", "./.")]
    if data.get("dp") is not None:
        parts.append(f"DP={data['dp']}")
    if data.get("gq") is not None:
        parts.append(f"GQ={data['gq']}")
    if data.get("ad") is not None:
        parts.append("AD=" + ",".join(str(x) for x in data["ad"]))
    return ":".join(parts)


def sample_alt_reads(sample: dict[str, Any], alt_idx: int) -> int | None:
    """Return ALT read count from AD for the requested ALT allele, if available."""
    ad = sample.get("ad")
    if not ad or len(ad) < 2:
        return None
    if alt_idx < len(ad):
        return int(ad[alt_idx])
    return int(sum(ad[1:]))


def sample_allele_balance(sample: dict[str, Any], alt_idx: int) -> float | None:
    """Return ALT allele fraction from AD (all alleles in denominator), if available."""
    ad = sample.get("ad")
    if not ad or len(ad) < 2:
        return None
    total = sum(ad)
    alt_reads = sample_alt_reads(sample, alt_idx)
    if total <= 0 or alt_reads is None:
        return None
    return alt_reads / total


def parent_state(
    parent_id: str,
    parsed_samples: dict[str, dict[str, Any]],
    alt_idx: int,
    min_parent_dp: int,
) -> dict[str, Any]:
    """Return genotype state for a parent, with an informative flag."""
    if not parent_id or parent_id not in parsed_samples:
        return {
            "present": False,
            "informative": False,
            "alt": False,
            "hom_ref": False,
            "het": False,
            "hom_alt": False,
            "dp": None,
            "gq": None,
            "alt_reads": None,
        }
    sample = parsed_samples[parent_id]
    counts = allele_counts(sample, alt_idx)
    dp = sample.get("dp")
    informative = counts["called_alleles"] > 0
    if informative and dp is not None and dp < min_parent_dp:
        informative = False
    return {
        "present": True,
        "informative": informative,
        "alt": counts["is_alt"],
        "hom_ref": counts["is_hom_ref"],
        "het": counts["is_het"],
        "hom_alt": counts["is_hom_alt"],
        "dp": dp,
        "gq": sample.get("gq"),
        "alt_reads": sample_alt_reads(sample, alt_idx),
        "called": counts["called_alleles"],
        "dp_missing": dp is None,
    }


def assess_de_novo_quality(
    proband_data: dict[str, Any],
    mother: dict[str, Any],
    father: dict[str, Any],
    alt_idx: int,
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    """Apply the chapter-18 heuristic individual filter to a de novo call.

    Returns ``(status, notes)`` where status is ``pass``, ``fail`` or
    ``uncertain`` (missing AD/GQ prevents a definitive assessment). Borderline
    or missing values are recorded transparently rather than silently treated
    as high-confidence DNMs.
    """
    issues: list[str] = []
    warnings: list[str] = []

    child_dp = proband_data.get("dp")
    if child_dp is None:
        warnings.append("child_dp_missing")
    elif child_dp < args.min_dp or child_dp > args.de_novo_max_dp:
        issues.append(f"child_dp={child_dp}")
    child_gq = proband_data.get("gq")
    if child_gq is None:
        warnings.append("child_gq_missing")
    elif child_gq < args.min_gq:
        issues.append(f"child_gq={child_gq}")
    child_ab = sample_allele_balance(proband_data, alt_idx)
    if child_ab is None:
        warnings.append("child_ab_missing_ad")
    elif child_ab < args.de_novo_min_ab or child_ab > args.de_novo_max_ab:
        issues.append(f"child_ab={child_ab:.3f}")

    for label, parent in (("mother", mother), ("father", father)):
        if not parent.get("present"):
            continue
        dp = parent.get("dp")
        if dp is None:
            warnings.append(f"{label}_dp_missing")
        elif dp < args.min_parent_dp or dp > args.de_novo_max_dp:
            issues.append(f"{label}_dp={dp}")
        gq = parent.get("gq")
        if gq is None:
            warnings.append(f"{label}_gq_missing")
        elif gq < args.min_parent_gq:
            issues.append(f"{label}_gq={gq}")
        alt_reads = parent.get("alt_reads")
        if alt_reads is None:
            warnings.append(f"{label}_ad_missing")
        elif alt_reads > 0:
            issues.append(f"{label}_alt_reads={alt_reads}")

    if issues:
        return "fail", issues + warnings
    if warnings:
        return "uncertain", warnings
    return "pass", []


def evaluate_inheritance(
    chrom: str,
    proband_sex: str,
    proband_counts: dict[str, Any],
    mother: dict[str, Any],
    father: dict[str, Any],
    has_pedigree: bool,
) -> dict[str, Any]:
    """Classify a variant in one affected sample.

    Returns a dict with inheritance_class, source, segregation_support,
    de_novo, recessive_candidate, dominant_candidate, notes.
    """
    notes: list[str] = []
    c = norm_chrom(chrom)
    is_hom = proband_counts["is_hom_alt"]
    is_het = proband_counts["is_het"]

    result: dict[str, Any] = {
        "inheritance_class": "unknown",
        "inheritance_source": "unknown",
        "segregation_support": False,
        "de_novo": False,
        "recessive_candidate": bool(is_hom),
        "dominant_candidate": False,
        "notes": notes,
    }

    if c == "X" and proband_sex == "XY":
        result["recessive_candidate"] = True
        if not has_pedigree or not mother["present"]:
            result["inheritance_class"] = "x_linked_male_no_maternal_data"
            result["inheritance_source"] = "unknown"
            notes.append("X chromosome in male; maternal genotype unavailable")
            return result
        if not mother["informative"]:
            result["inheritance_class"] = "x_linked_male_mother_uninformative"
            result["inheritance_source"] = "maternal"
            notes.append("maternal genotype missing/low depth")
            return result
        if mother["hom_ref"] and (not father["present"] or not father["alt"]):
            result.update(
                inheritance_class="x_linked_de_novo",
                inheritance_source="de_novo_maternal",
                segregation_support=True,
                de_novo=True,
                dominant_candidate=True,
            )
        elif mother["het"]:
            result.update(
                inheritance_class="x_linked_maternal_carrier",
                inheritance_source="maternal",
                segregation_support=True,
            )
        elif mother["hom_alt"]:
            result.update(
                inheritance_class="x_linked_maternal_homozygous",
                inheritance_source="maternal",
                segregation_support=bool(mother.get("affected")),
            )
            notes.append("mother homozygous alt on X; verify phenotype/penetrance")
        else:
            result.update(
                inheritance_class="x_linked_unknown",
                inheritance_source="unknown",
            )
        return result

    if c == "Y":
        result["dominant_candidate"] = bool(is_het or is_hom)
        if not has_pedigree or not father["present"]:
            result["inheritance_class"] = "y_linked_no_paternal_data"
            return result
        if father["informative"]:
            if father["alt"]:
                result.update(
                    inheritance_class="y_linked_paternal",
                    inheritance_source="paternal",
                    segregation_support=True,
                )
            else:
                result.update(
                    inheritance_class="y_linked_de_novo",
                    inheritance_source="de_novo_paternal",
                    segregation_support=True,
                    de_novo=True,
                    dominant_candidate=True,
                )
        return result

    # Autosomal or X in female.
    if is_hom:
        result["recessive_candidate"] = True
        if not has_pedigree or (not mother["present"] and not father["present"]):
            result["inheritance_class"] = "homozygous_no_parental_data"
            notes.append("homozygous alt without parental genotypes")
            return result
        m_ok = mother["informative"]
        f_ok = father["informative"]
        if m_ok and f_ok and mother["het"] and father["het"]:
            result.update(
                inheritance_class="autosomal_recessive_homozygous",
                inheritance_source="both_parents_carriers",
                segregation_support=True,
            )
        elif m_ok and f_ok and mother["hom_ref"] and father["hom_ref"]:
            result.update(
                inheritance_class="de_novo_homozygous",
                inheritance_source="de_novo",
                segregation_support=True,
                de_novo=True,
                dominant_candidate=False,
            )
            notes.append("homozygous de novo call; consider UPD/deletion and confirm")
        elif (m_ok and mother["hom_alt"]) or (f_ok and father["hom_alt"]):
            parent_affected = (m_ok and mother["hom_alt"] and mother.get("affected")) or (
                f_ok and father["hom_alt"] and father.get("affected")
            )
            result.update(
                inheritance_class="inherited_homozygous_parent",
                inheritance_source="parent_homozygous",
                segregation_support=bool(parent_affected),
            )
        elif (m_ok and mother["het"]) or (f_ok and father["het"]):
            result.update(
                inheritance_class="homozygous_single_parent_carrier",
                inheritance_source="single_parent_carrier",
                segregation_support=False,
            )
            notes.append("only one parent carries the allele; possible UPD/deletion/de novo - confirm")
        else:
            result["inheritance_class"] = "homozygous_parental_data_insufficient"
            notes.append("parental genotypes missing or uninformative")
        return result

    if is_het:
        if not has_pedigree or (not mother["present"] and not father["present"]):
            result["inheritance_class"] = "singleton_het"
            result["inheritance_source"] = "singleton"
            notes.append("heterozygous variant without parental data")
            return result
        m_ok = mother["informative"]
        f_ok = father["informative"]
        m_alt = m_ok and mother["alt"]
        f_alt = f_ok and father["alt"]
        m_hom_ref = m_ok and mother["hom_ref"]
        f_hom_ref = f_ok and father["hom_ref"]
        if m_hom_ref and f_hom_ref:
            result.update(
                inheritance_class="de_novo",
                inheritance_source="de_novo",
                segregation_support=True,
                de_novo=True,
                dominant_candidate=True,
            )
        elif m_alt and f_alt:
            result.update(
                inheritance_class="inherited_both_parents_carriers",
                inheritance_source="both_parents",
                segregation_support=False,
            )
        elif m_alt and f_hom_ref:
            if mother.get("affected"):
                result.update(
                    inheritance_class="dominant_inherited_affected_parent",
                    inheritance_source="maternal",
                    segregation_support=True,
                    dominant_candidate=True,
                )
            elif mother["hom_alt"]:
                result.update(
                    inheritance_class="inherited_homozygous_parent",
                    inheritance_source="maternal",
                    segregation_support=bool(mother.get("affected")),
                )
            else:
                result.update(
                    inheritance_class="inherited_unaffected_parent",
                    inheritance_source="maternal",
                    segregation_support=False,
                )
                notes.append("inherited from unaffected mother; reduced penetrance possible")
        elif f_alt and m_hom_ref:
            if father.get("affected"):
                result.update(
                    inheritance_class="dominant_inherited_affected_parent",
                    inheritance_source="paternal",
                    segregation_support=True,
                    dominant_candidate=True,
                )
            elif father["hom_alt"]:
                result.update(
                    inheritance_class="inherited_homozygous_parent",
                    inheritance_source="paternal",
                    segregation_support=bool(father.get("affected")),
                )
            else:
                result.update(
                    inheritance_class="inherited_unaffected_parent",
                    inheritance_source="paternal",
                    segregation_support=False,
                )
                notes.append("inherited from unaffected father; reduced penetrance possible")
        elif (not m_ok and f_ok) or (not f_ok and m_ok):
            # One parent informative and hom-ref, the other missing.
            informative_alt = (m_ok and m_alt) or (f_ok and f_alt)
            if not informative_alt:
                result.update(
                    inheritance_class="partial_pedigree_het",
                    inheritance_source="unknown",
                    segregation_support=False,
                )
                notes.append("one parent genotype unavailable")
            else:
                result.update(
                    inheritance_class="inherited_unaffected_parent",
                    inheritance_source="partial",
                    segregation_support=False,
                    dominant_candidate=False,
                )
        else:
            result.update(
                inheritance_class="partial_pedigree_het",
                inheritance_source="unknown",
                segregation_support=False,
            )
            notes.append("parental genotypes missing or uninformative")
        return result

    return result


def genotype_origin(mother: dict[str, Any], father: dict[str, Any]) -> str:
    if not mother["present"] and not father["present"]:
        return "unknown"
    m_alt = mother["informative"] and mother["alt"]
    f_alt = father["informative"] and father["alt"]
    if m_alt and f_alt:
        return "both"
    if m_alt:
        return "maternal"
    if f_alt:
        return "paternal"
    if mother["informative"] and father["informative"]:
        return "de_novo"
    return "unknown"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    panel = load_panel(args.panel)
    exclusion_counts: Counter[str] = Counter()
    flags_counts: Counter[str] = Counter()
    de_novo_quality_counts: Counter[str] = Counter()
    rows: list[dict[str, Any]] = []
    internal: list[dict[str, Any]] = []

    with VCFReader(args.vcf) as reader:
        vcf_samples = reader.samples
        families, family_notes = build_families(args.ped, vcf_samples)
        ped_samples = set()
        for fam in families.values():
            ped_samples.update(fam["members"])
        total_records = 0
        total_alt_alleles = 0

        for record in reader:
            total_records += 1
            alts = [a for a in record["alt"].split(",") if a]
            total_alt_alleles += len(alts)
            if not alts:
                exclusion_counts["no_alt"] += 1
                continue
            info = record["info"]
            csq_raw = info.get("CSQ")
            csq_entries = []
            if isinstance(csq_raw, str) and csq_raw:
                from germline_common import parse_csq_entries

                csq_entries = parse_csq_entries(csq_raw, reader.csq_fields)

            parsed_samples: dict[str, dict[str, Any]] = {}
            for sample_name in vcf_samples:
                raw = record["sample_fields"].get(sample_name, ".")
                parsed_samples[sample_name] = parse_sample_field(raw, record["format"])

            for alt_idx, alt in enumerate(alts, start=1):
                if (alt.startswith("<") or alt == "*") and not args.keep_symbolic:
                    exclusion_counts["symbolic_variant"] += 1
                    continue
                entry = select_vep_entry(csq_entries, alt)
                ann = extract_annotation(info, entry, alt)

                # Variant-level filters.
                filter_val = (record["filter"] or "").strip()
                if not args.allow_filtered and filter_val not in {"PASS", ".", ""}:
                    exclusion_counts["filtered_out"] += 1
                    continue
                if record["qual"] is not None and record["qual"] < args.min_qual:
                    exclusion_counts["low_qual"] += 1
                    continue
                if not ann["consequence_raw"] and not ann["gene"]:
                    exclusion_counts["unannotated"] += 1
                    continue
                consequence_class = ann["consequence_class"]
                if consequence_class not in CODING_CLASSES:
                    if consequence_class == "synonymous" and args.keep_synonymous:
                        pass
                    elif args.keep_noncoding:
                        pass
                    else:
                        exclusion_counts["consequence_excluded"] += 1
                        continue
                if panel and ann["gene"].upper() not in panel:
                    exclusion_counts["not_in_panel"] += 1
                    continue
                if ann["gnomad_af"] is not None and ann["gnomad_af"] > args.max_af:
                    exclusion_counts["common_variant"] += 1
                    continue
                if ann["gnomad_af"] is None:
                    flags_counts["af_missing"] += 1

                produced_for_this_alt = False
                any_affected_carrier = False

                for fam_id, family in families.items():
                    affected_carriers: list[tuple[str, dict[str, Any]]] = []
                    for sample_name in family["affected"]:
                        if sample_name not in vcf_samples:
                            continue
                        sample_data = parsed_samples[sample_name]
                        counts = allele_counts(sample_data, alt_idx)
                        if not counts["is_alt"]:
                            continue
                        any_affected_carrier = True
                        if sample_data.get("dp") is not None and sample_data["dp"] < args.min_dp:
                            exclusion_counts["affected_low_dp"] += 1
                            continue
                        if sample_data.get("gq") is not None and sample_data["gq"] < args.min_gq:
                            exclusion_counts["affected_low_gq"] += 1
                            continue
                        affected_carriers.append((sample_name, sample_data))

                    if not affected_carriers:
                        continue

                    sample_meta = family["ped"]
                    # Evaluate inheritance on the first passing affected carrier;
                    # additional affected carriers are listed separately.
                    proband_name, proband_data = affected_carriers[0]
                    proband_counts = allele_counts(proband_data, alt_idx)
                    info_row = sample_meta.get(proband_name, {})
                    father_id = info_row.get("father", "")
                    mother_id = info_row.get("mother", "")
                    mother = parent_state(mother_id, parsed_samples, alt_idx, args.min_parent_dp)
                    father = parent_state(father_id, parsed_samples, alt_idx, args.min_parent_dp)
                    if mother["present"]:
                        mother["affected"] = sample_meta.get(mother_id, {}).get("status") == "affected"
                    if father["present"]:
                        father["affected"] = sample_meta.get(father_id, {}).get("status") == "affected"
                    has_pedigree = bool(father_id or mother_id)
                    proband_sex = info_row.get("sex_label", "NA")
                    inheritance = evaluate_inheritance(
                        record["chrom"],
                        proband_sex,
                        proband_counts,
                        mother,
                        father,
                        has_pedigree,
                    )

                    de_novo_quality = "not_de_novo"
                    de_novo_qc_notes: list[str] = []
                    if inheritance["de_novo"]:
                        de_novo_quality, de_novo_qc_notes = assess_de_novo_quality(
                            proband_data, mother, father, alt_idx, args
                        )
                        de_novo_quality_counts[de_novo_quality] += 1
                        if de_novo_quality == "fail" and not args.keep_de_novo_failed:
                            exclusion_counts["de_novo_qc_failed"] += 1
                            continue

                    flags: list[str] = []
                    notes: list[str] = list(inheritance["notes"])
                    if ann["gnomad_af"] is None:
                        flags.append("af_missing")
                    elif ann["gnomad_af"] <= 0.0001:
                        flags.append("af_very_rare")
                    if proband_data.get("dp") is None:
                        flags.append("dp_missing")
                    if proband_data.get("gq") is None:
                        flags.append("gq_missing")
                    if mother["present"] and mother.get("dp_missing"):
                        flags.append("maternal_dp_missing")
                    if father["present"] and father.get("dp_missing"):
                        flags.append("paternal_dp_missing")
                    if ann["clinvar_class"] in {"benign", "likely_benign"}:
                        flags.append("clinvar_benign")
                    if ann["clinvar_class"] in {"pathogenic", "likely_pathogenic"}:
                        flags.append("clinvar_pathogenic")
                    if inheritance["de_novo"]:
                        flags.append("de_novo")
                        if de_novo_quality == "fail":
                            flags.append("de_novo_qc_fail")
                        elif de_novo_quality == "uncertain":
                            flags.append("de_novo_qc_uncertain")
                    if ann["consequence_class"] == "LoF":
                        flags.append("lof")
                    for flag in flags:
                        flags_counts[flag] += 1

                    variant_id = f"{record['chrom']}:{record['pos']}:{record['ref']}>{alt}"
                    family_members = family["members"]
                    genotypes_parts = []
                    for member in family_members:
                        if member in parsed_samples:
                            genotypes_parts.append(
                                fmt_genotype(member, parsed_samples[member], sample_meta.get(member, {}))
                            )
                    affected_parts = [
                        fmt_genotype(name, data, sample_meta.get(name, {}))
                        for name, data in affected_carriers
                    ]
                    parent_parts = []
                    if mother["present"]:
                        parent_parts.append(fmt_genotype(mother_id, parsed_samples[mother_id], sample_meta.get(mother_id, {})))
                    if father["present"]:
                        parent_parts.append(fmt_genotype(father_id, parsed_samples[father_id], sample_meta.get(father_id, {})))

                    row: dict[str, Any] = {
                        "VARIANT_ID": variant_id,
                        "CHROM": record["chrom"],
                        "POS": record["pos"],
                        "REF": record["ref"],
                        "ALT": alt,
                        "RSID": record["id"],
                        "FILTER": filter_val,
                        "QUAL": record["qual"] if record["qual"] is not None else "",
                        "GENE": ann["gene"],
                        "TRANSCRIPT": ann["transcript"],
                        "TRANSCRIPT_BIOTYPE": ann["transcript_biotype"],
                        "MANE_SELECT": ann["mane_select"],
                        "CONSEQUENCE": ann["consequence"],
                        "CONSEQUENCE_CLASS": ann["consequence_class"],
                        "CONSEQUENCE_TERMS": ",".join(ann["consequence_terms"]),
                        "IMPACT": ann["impact"],
                        "HGVSC": ann["hgvsc"],
                        "HGVSP": ann["hgvsp"],
                        "GNOMAD_AF": ann["gnomad_af"] if ann["gnomad_af"] is not None else "",
                        "CLINVAR_SIG": ann["clinvar_sig"],
                        "CLINVAR_CLASS": ann["clinvar_class"],
                        "CADD_PHRED": ann["cadd_phred"] if ann["cadd_phred"] is not None else "",
                        "REVEL": ann["revel"] if ann["revel"] is not None else "",
                        "FAMILY_ID": fam_id,
                        "AFFECTED_SAMPLES": ",".join(name for name, _ in affected_carriers),
                        "AFFECTED_GENOTYPES": "; ".join(affected_parts),
                        "PARENT_GENOTYPES": "; ".join(parent_parts),
                        "GENOTYPES": "; ".join(genotypes_parts),
                        "INHERITANCE_CLASS": inheritance["inheritance_class"],
                        "INHERITANCE_SOURCE": inheritance["inheritance_source"],
                        "SEGREGATION_SUPPORT": "true" if inheritance["segregation_support"] else "false",
                        "DE_NOVO": "true" if inheritance["de_novo"] else "false",
                        "DE_NOVO_QUALITY": de_novo_quality,
                        "DE_NOVO_QC_NOTES": "; ".join(de_novo_qc_notes),
                        "RECESSIVE_CANDIDATE": "true" if inheritance["recessive_candidate"] else "false",
                        "DOMINANT_CANDIDATE": "true" if inheritance["dominant_candidate"] else "false",
                        "COMPOUND_HET": "false",
                        "REQUIRES_PHASE": "false",
                        "FAMILY_AFFECTED_COUNT": len(family["affected"]),
                        "FLAGS": ",".join(sorted(set(flags))),
                        "NOTES": "; ".join(notes),
                    }
                    rows.append(row)
                    internal.append(
                        {
                            "row": row,
                            "family_id": fam_id,
                            "proband": proband_name,
                            "gene": ann["gene"].upper(),
                            "is_het": bool(proband_counts["is_het"]),
                            "is_hom": bool(proband_counts["is_hom_alt"]),
                            "origin": genotype_origin(mother, father),
                            "parent_mother_present": mother["present"],
                            "parent_father_present": father["present"],
                        }
                    )
                    produced_for_this_alt = True

                if not produced_for_this_alt and not any_affected_carrier:
                    exclusion_counts["not_present_in_affected"] += 1

    # Compound heterozygous candidate pass: group het rows by family + proband + gene.
    groups: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for entry in internal:
        if entry["gene"] and entry["is_het"]:
            groups[(entry["family_id"], entry["proband"], entry["gene"])].append(entry)
    for (_fam_id, _proband, gene), entries in groups.items():
        if len(entries) < 2:
            continue
        if any(e["is_hom"] for e in entries):
            continue
        origins = {e["origin"] for e in entries}
        has_biparental = "maternal" in origins and "paternal" in origins
        has_de_novo_plus = "de_novo" in origins and bool(origins - {"de_novo", "unknown"})
        for e in entries:
            row = e["row"]
            row["COMPOUND_HET"] = "true"
            if has_biparental or has_de_novo_plus:
                if has_de_novo_plus and e["origin"] in {"de_novo"}:
                    cls = "compound_het_de_novo_plus_inherited"
                else:
                    cls = "compound_het_biparental"
                row["INHERITANCE_CLASS"] = cls
                row["SEGREGATION_SUPPORT"] = "true"
                row["RECESSIVE_CANDIDATE"] = "true"
                row["INHERITANCE_SOURCE"] = e["origin"]
                note = (
                    f"multiple heterozygous variants in {gene}; parental origin compatible with trans "
                    "(phase not directly measured; confirm)"
                )
                row["NOTES"] = (row["NOTES"] + "; " + note).strip("; ")
            else:
                row["INHERITANCE_CLASS"] = "compound_het_unphased"
                row["REQUIRES_PHASE"] = "true"
                row["RECESSIVE_CANDIDATE"] = "true"
                note = f"multiple heterozygous variants in {gene}; phase confirmation required"
                row["NOTES"] = (row["NOTES"] + "; " + note).strip("; ")

    out_tsv = os.path.join(args.outdir, f"{args.prefix}.clinical_candidates.tsv")
    write_tsv(out_tsv, rows, COLUMNS)

    class_counts = Counter(row["INHERITANCE_CLASS"] for row in rows)
    summary = {
        "input_vcf": args.vcf,
        "ped": args.ped,
        "panel": args.panel,
        "panel_size": len(panel),
        "thresholds": {
            "max_af": args.max_af,
            "min_dp": args.min_dp,
            "min_gq": args.min_gq,
            "min_parent_dp": args.min_parent_dp,
            "min_parent_gq": args.min_parent_gq,
            "de_novo_max_dp": args.de_novo_max_dp,
            "de_novo_min_ab": args.de_novo_min_ab,
            "de_novo_max_ab": args.de_novo_max_ab,
            "min_qual": args.min_qual,
            "allow_filtered": args.allow_filtered,
            "keep_synonymous": args.keep_synonymous,
            "keep_noncoding": args.keep_noncoding,
            "keep_symbolic": args.keep_symbolic,
            "keep_de_novo_failed": args.keep_de_novo_failed,
        },
        "total_vcf_records": total_records,
        "total_alt_alleles": total_alt_alleles,
        "candidate_rows": len(rows),
        "exclusions": dict(exclusion_counts),
        "row_flags": dict(flags_counts),
        "de_novo_quality": dict(de_novo_quality_counts),
        "inheritance_classes": dict(class_counts),
        "family_notes": family_notes,
        "outputs": {"clinical_candidates": out_tsv},
    }
    write_json(os.path.join(args.outdir, f"{args.prefix}.filter_summary.json"), summary)
    print(
        f"Family-aware filter: {len(rows)} candidate row(s) from {total_records} record(s); "
        f"exclusions={dict(exclusion_counts)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

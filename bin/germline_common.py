"""Shared, dependency-free helpers for the germline WES/WGS clinical layer.

All scripts in ``bin/`` are deliberately written against the Python standard
library so that they can run in a minimal ``python:3.12-slim`` container or on
a login node without a conda environment. The helpers here implement a small,
defensive subset of VCF / PED parsing sufficient for the annotation schemas
produced by GATK4 and Ensembl VEP.
"""

from __future__ import annotations

import gzip
import math
import os
import re
from typing import Any, Iterator

# VEP consequence terms ordered from most to least severe. This is a pragmatic
# ordering for prioritisation, not a replacement for VEP's IMPACT field.
CONSEQUENCE_RANK: list[str] = [
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "transcript_amplification",
    "feature_elongation",
    "feature_truncation",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
    "coding_sequence_variant",
    "mature_miRNA_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "NMD_transcript_variant",
    "non_coding_transcript_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "intergenic_variant",
]

CONSEQUENCE_RANK_INDEX: dict[str, int] = {term: idx for idx, term in enumerate(CONSEQUENCE_RANK)}

# Protein-truncating / canonical splice consequences (PVS1-relevant class).
LOF_TERMS: set[str] = {
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
}

MISSENSE_TERMS: set[str] = {"missense_variant", "protein_altering_variant"}
INFRAME_TERMS: set[str] = {"inframe_insertion", "inframe_deletion"}
SPLICE_REGION_TERMS: set[str] = {
    "splice_region_variant",
    "splice_donor_5th_base_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
}
SYNONYMOUS_TERMS: set[str] = {"synonymous_variant", "stop_retained_variant", "start_retained_variant"}
CODING_CLASSES: set[str] = {"LoF", "missense", "inframe", "splice_region", "coding_other"}


def open_text(path: str | os.PathLike[str]):
    """Open a plain or gzip-compressed text file in UTF-8 text mode."""
    path_str = os.fspath(path)
    if path_str.endswith(".gz"):
        return gzip.open(path_str, "rt", encoding="utf-8", errors="replace")
    return open(path_str, "rt", encoding="utf-8", errors="replace")


def norm_chrom(chrom: str) -> str:
    """Return chromosome name without a leading ``chr`` (uppercase X/Y/M)."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c in {"x", "X"}:
        return "X"
    if c in {"y", "Y"}:
        return "Y"
    if c in {"m", "M", "mt", "MT"}:
        return "M"
    return c


def split_consequences(consequence: str | None) -> list[str]:
    """Split VEP consequence strings (``&`` or ``,`` separated) into terms."""
    if not consequence:
        return []
    return [t for t in re.split(r"[&,]", consequence.strip()) if t]


def worst_consequence(consequence: str | None) -> tuple[str, str, str]:
    """Return ``(term, class, impact)`` for a VEP consequence string.

    ``class`` is one of LoF, missense, inframe, splice_region, synonymous,
    noncoding or other.
    """
    terms = split_consequences(consequence)
    if not terms:
        return "", "other", "MODIFIER"
    known = [t for t in terms if t in CONSEQUENCE_RANK_INDEX]
    if known:
        best = min(known, key=lambda t: CONSEQUENCE_RANK_INDEX[t])
    else:
        best = terms[0]
    return best, consequence_class(terms), impact_from_consequence(best)


def consequence_class(terms: list[str]) -> str:
    term_set = set(terms)
    if term_set & LOF_TERMS:
        return "LoF"
    if term_set & MISSENSE_TERMS:
        return "missense"
    if term_set & INFRAME_TERMS:
        return "inframe"
    if term_set & SPLICE_REGION_TERMS:
        return "splice_region"
    if term_set & SYNONYMOUS_TERMS:
        return "synonymous"
    if term_set & {"coding_sequence_variant"}:
        return "coding_other"
    if term_set & {
        "intron_variant",
        "5_prime_UTR_variant",
        "3_prime_UTR_variant",
        "non_coding_transcript_exon_variant",
        "NMD_transcript_variant",
        "non_coding_transcript_variant",
        "upstream_gene_variant",
        "downstream_gene_variant",
        "intergenic_variant",
        "mature_miRNA_variant",
    }:
        return "noncoding"
    return "other"


def impact_from_consequence(term: str) -> str:
    if term in LOF_TERMS:
        return "HIGH"
    if term in MISSENSE_TERMS or term in INFRAME_TERMS:
        return "MODERATE"
    if term in SPLICE_REGION_TERMS or term in SYNONYMOUS_TERMS:
        return "LOW"
    return "MODIFIER"


def parse_float(value: Any) -> float | None:
    """Parse the first finite float from a VCF annotation value."""
    if value is None:
        return None
    text = str(value).strip()
    if text in {"", ".", "NA", "N/A", "nan", "-"}:
        return None
    # VEP sometimes emits comma-separated per-allele / per-population values.
    best: float | None = None
    for token in re.split(r"[,&/]", text):
        token = token.strip()
        if not token:
            continue
        try:
            val = float(token)
        except ValueError:
            continue
        if math.isfinite(val):
            best = val if best is None else max(best, val)
    return best


def parse_info(info_str: str) -> dict[str, str | bool]:
    """Parse a VCF INFO field into a dict.

    Flags are represented as ``True``; key=value entries as strings.
    """
    out: dict[str, str | bool] = {}
    if not info_str or info_str == ".":
        return out
    for entry in info_str.split(";"):
        if not entry:
            continue
        if "=" in entry:
            key, value = entry.split("=", 1)
            out[key] = value
        else:
            out[entry] = True
    return out


def parse_csq_format(header_line: str) -> list[str]:
    """Extract the ``Format:`` field list from a VEP CSQ header line."""
    match = re.search(r"Format:\s*([^\"]+)", header_line)
    if not match:
        return []
    return [f.strip() for f in match.group(1).split("|")]


def parse_csq_entries(csq_value: str, csq_fields: list[str]) -> list[dict[str, str]]:
    """Expand a VEP CSQ INFO value into a list of annotation dicts."""
    entries: list[dict[str, str]] = []
    fields = csq_fields or []
    for raw in csq_value.split(","):
        if not raw:
            continue
        parts = raw.split("|")
        if fields:
            entry = {fields[i]: (parts[i] if i < len(parts) else "") for i in range(len(fields))}
        else:
            # Fallback positional layout (VEP default minimal order).
            entry = {
                "Allele": parts[0] if len(parts) > 0 else "",
                "Consequence": parts[1] if len(parts) > 1 else "",
                "IMPACT": parts[2] if len(parts) > 2 else "",
                "SYMBOL": parts[3] if len(parts) > 3 else "",
                "Gene": parts[4] if len(parts) > 4 else "",
                "Feature_type": parts[5] if len(parts) > 5 else "",
                "Feature": parts[6] if len(parts) > 6 else "",
                "HGVSc": parts[10] if len(parts) > 10 else "",
                "HGVSp": parts[11] if len(parts) > 11 else "",
            }
        entries.append(entry)
    return entries


def _is_truthy_flag(value: str | None) -> bool:
    return str(value or "").strip().upper() in {"YES", "TRUE", "1", "Y"}


def has_mane_annotation(entry: dict[str, str]) -> bool:
    """Return True when a VEP CSQ entry has a MANE transcript identifier."""
    for key in ("MANE_SELECT", "MANE_PLUS_CLINICAL"):
        value = str(entry.get(key, "")).strip()
        if value and value not in {".", "-", "NA"}:
            return True
    return False


def _entry_sort_key(entry: dict[str, str]) -> tuple[int, int]:
    """Order CSQ entries by transcript priority, then consequence severity.

    Clinical reporting should prefer a MANE Select transcript over a
    non-canonical transcript, even when the latter has a more severe
    consequence. Canonical transcripts are preferred next, and the most
    severe consequence breaks ties (or is used when no transcript flags are
    available).
    """
    consequence = entry.get("Consequence", "")
    terms = split_consequences(consequence)
    ranks = [CONSEQUENCE_RANK_INDEX[t] for t in terms if t in CONSEQUENCE_RANK_INDEX]
    severity = min(ranks) if ranks else len(CONSEQUENCE_RANK) + 1
    if has_mane_annotation(entry):
        transcript_priority = 0
    elif _is_truthy_flag(entry.get("CANONICAL")):
        transcript_priority = 1
    else:
        transcript_priority = 2
    return (transcript_priority, severity)


def select_vep_entry(entries: list[dict[str, str]], alt: str) -> dict[str, str]:
    """Pick the representative VEP CSQ entry for ``alt``.

    Prefer MANE Select / MANE Plus Clinical, then canonical transcripts, then
    the most severe consequence among the remaining entries.
    """
    if not entries:
        return {}
    matching = [e for e in entries if e.get("Allele", "") in {alt, alt.strip("<DEL>")}]
    pool = matching or entries
    return min(pool, key=_entry_sort_key)


def extract_annotation(info: dict[str, str | bool], csq_entry: dict[str, str], alt: str) -> dict[str, Any]:
    """Normalise gene / consequence / frequency / clinical annotations.

    Works with VEP CSQ output as well as simpler custom-annotated VCFs where
    fields are stored directly in INFO (useful for testing and for pipelines
    that use bcftools annotate instead of VEP).
    """

    def info_str(*keys: str) -> str | None:
        for key in keys:
            val = info.get(key)
            if val is True:
                continue
            if val not in (None, ""):
                return str(val)
        return None

    def info_float(*keys: str) -> float | None:
        for key in keys:
            val = parse_float(info.get(key) if info.get(key) is not True else None)
            if val is not None:
                return val
        return None

    def csq_str(*keys: str) -> str | None:
        for key in keys:
            val = csq_entry.get(key)
            if val not in (None, ""):
                return str(val)
        return None

    def csq_float(*keys: str) -> float | None:
        for key in keys:
            val = parse_float(csq_entry.get(key))
            if val is not None:
                return val
        return None

    # --- gene ------------------------------------------------------------
    gene = csq_str("SYMBOL", "Gene", "SYMBOL_SOURCE") or info_str("GENE", "SYMBOL", "GENE_SYMBOL") or ""

    # --- consequence -----------------------------------------------------
    consequence_raw = csq_str("Consequence") or info_str("CONSEQUENCE", "VEP_CONSEQUENCE") or ""
    term, consequence_class, derived_impact = worst_consequence(consequence_raw)
    terms = split_consequences(consequence_raw)
    impact = csq_str("IMPACT") or info_str("IMPACT") or derived_impact

    # --- allele frequency ------------------------------------------------
    # Use the maximum of every available population/gNomAD frequency so that
    # filtering is conservative. Missing means "not observed / not annotated".
    af_candidates: list[float] = []
    for key in (
        "GNOMAD_POPMAX_AF",
        "gnomad_popmax_af",
        "GNOMAD_AF",
        "gnomAD_AF",
        "gnomad_af",
        "MAX_AF",
        "max_af",
    ):
        val = info.get(key)
        if val is True:
            continue
        parsed = parse_float(val)
        if parsed is not None:
            af_candidates.append(parsed)
    # Note: bare INFO/AF is deliberately not used. GATK GenotypeGVCFs writes the
    # cohort allele fraction there (e.g. 0.5 for a het), which is not a population
    # frequency and would otherwise mark every variant as common. VEP CSQ AF is
    # handled from csq_entry below.
    for key, val in csq_entry.items():
        if not val:
            continue
        key_u = key.upper()
        if key_u == "AF" or (key_u.startswith("GNOMAD") and key_u.endswith("_AF")) or key_u == "MAX_AF":
            parsed = parse_float(val)
            if parsed is not None:
                af_candidates.append(parsed)
    af = max(af_candidates) if af_candidates else None

    # --- ClinVar ---------------------------------------------------------
    clinvar = (
        info_str("CLINVAR_CLNSIG", "CLINVAR_SIG", "CLNSIG", "CLIN_SIG")
        or csq_str("CLIN_SIG", "CLINVAR_CLNSIG", "CLINVAR_SIG")
        or ""
    )
    clinvar_norm = clinvar.replace("_", " ").replace("&", " / ").strip()
    clinvar_class = classify_clinvar(clinvar_norm)

    # --- in-silico predictors -------------------------------------------
    cadd = csq_float("CADD_PHRED", "CADD_RAW", "CADD")
    if cadd is None:
        cadd = info_float("CADD_PHRED", "CADD")
    revel = csq_float("REVEL") if csq_float("REVEL") is not None else info_float("REVEL")
    if revel is None:
        # Some VEP configurations encode REVEL inside a composite field.
        revel = info_float("REVEL_SCORE")

    return {
        "gene": gene,
        "transcript": csq_str("Feature") or info_str("FEATURE", "TRANSCRIPT") or "",
        "transcript_biotype": csq_str("BIOTYPE") or info_str("BIOTYPE", "TRANSCRIPT_BIOTYPE") or "",
        "mane_select": csq_str("MANE_SELECT", "MANE_PLUS_CLINICAL") or "",
        "canonical": "yes" if _is_truthy_flag(csq_entry.get("CANONICAL")) else "",
        "consequence_raw": consequence_raw,
        "consequence": term,
        "consequence_terms": terms,
        "consequence_class": consequence_class,
        "impact": impact,
        "hgvsc": csq_str("HGVSc") or info_str("HGVSC", "HGVSc") or "",
        "hgvsp": csq_str("HGVSp") or info_str("HGVSP", "HGVSp") or "",
        "gnomad_af": af,
        "clinvar_sig": clinvar_norm,
        "clinvar_class": clinvar_class,
        "cadd_phred": cadd,
        "revel": revel,
    }


def classify_clinvar(raw: str) -> str:
    """Coarse ClinVar class: pathogenic / likely_pathogenic / benign / uncertain."""
    text = (raw or "").lower()
    if not text:
        return "not_annotated"
    if "conflicting" in text:
        return "conflicting"
    if re.search(r"(?<!likely )pathogenic", text) and "benign" not in text:
        return "pathogenic"
    if "likely pathogenic" in text or "likely_pathogenic" in text:
        return "likely_pathogenic"
    if "likely benign" in text or "likely_benign" in text:
        return "likely_benign"
    if "benign" in text and "pathogenic" not in text:
        return "benign"
    if "uncertain" in text or "vus" in text:
        return "uncertain"
    return "other"


def parse_gt_alleles(gt: str) -> tuple[list[int | None], bool]:
    """Return ``(alleles, phased)`` for a GT string.

    Missing alleles are ``None``. A fully missing GT (``./.``) is represented
    as an empty list so callers can distinguish "no call" from hom-reference.
    """
    if not gt or gt in {".", "./.", ".|.", ".\\."}:
        return [], False
    phased = "|" in gt
    out: list[int | None] = []
    for token in re.split(r"[/|]", gt):
        if token in {".", ""}:
            out.append(None)
        else:
            try:
                out.append(int(token))
            except ValueError:
                out.append(None)
    # A call with all missing alleles is no call.
    if all(a is None for a in out):
        return [], phased
    return out, phased


def parse_sample_field(sample_field: str, fmt: list[str]) -> dict[str, Any]:
    """Parse a VCF FORMAT/sample column into a dict of fields."""
    values = sample_field.split(":")
    rec: dict[str, str] = {}
    for idx, key in enumerate(fmt):
        rec[key] = values[idx] if idx < len(values) else "."
    gt = rec.get("GT", ".")
    alleles, phased = parse_gt_alleles(gt)
    dp = parse_int(rec.get("DP"))
    gq = parse_int(rec.get("GQ"))
    ad = parse_ad(rec.get("AD"))
    return {
        "gt": gt,
        "alleles": alleles,
        "phased": phased,
        "dp": dp,
        "gq": gq,
        "ad": ad,
        "raw": rec,
    }


def parse_int(value: Any) -> int | None:
    if value is None:
        return None
    text = str(value).strip()
    if text in {"", ".", "NA"}:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def parse_ad(value: Any) -> list[int] | None:
    if value is None:
        return None
    text = str(value).strip()
    if text in {"", "."}:
        return None
    try:
        return [int(float(x)) for x in text.split(",") if x not in {"", "."}]
    except ValueError:
        return None


def allele_counts(sample: dict[str, Any], alt_index: int = 1) -> dict[str, Any]:
    """Summarise alt allele counts for a parsed sample at ``alt_index``."""
    alleles = sample.get("alleles", [])
    called = [a for a in alleles if a is not None]
    alt_count = sum(1 for a in alleles if a == alt_index)
    ref_count = sum(1 for a in alleles if a == 0)
    total = len(called)
    return {
        "alt_count": alt_count,
        "ref_count": ref_count,
        "called_alleles": total,
        "is_alt": alt_count > 0,
        "is_het": alt_count > 0 and alt_count < total,
        "is_hom_alt": total > 0 and alt_count == total,
        "is_hom_ref": total > 0 and alt_count == 0,
    }


class VCFReader:
    """Streaming VCF reader with header metadata access.

    Usage::

        with VCFReader(path) as reader:
            for record in reader:
                ...
            samples = reader.samples
            csq_fields = reader.csq_fields
    """

    def __init__(self, path: str | os.PathLike[str]):
        self.path = os.fspath(path)
        self._handle = None
        self.meta_lines: list[str] = []
        self.header_line = ""
        self.samples: list[str] = []
        self.csq_fields: list[str] = []

    def __enter__(self) -> "VCFReader":
        self._handle = open_text(self.path)
        for line in self._handle:
            if line.startswith("##"):
                self.meta_lines.append(line.rstrip("\n"))
                if "ID=CSQ" in line:
                    self.csq_fields = parse_csq_format(line)
            elif line.startswith("#CHROM"):
                self.header_line = line.rstrip("\n")
                cols = self.header_line.split("\t")
                self.samples = cols[9:] if len(cols) > 9 else []
                break
        else:
            self._handle.close()
            raise ValueError(f"{self.path}: no #CHROM header line found")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        if self._handle is not None:
            self._handle.close()

    def __iter__(self) -> Iterator[dict[str, Any]]:
        assert self._handle is not None
        for line in self._handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            fmt = fields[8].split(":") if len(fields) > 8 else []
            sample_fields: dict[str, str] = {}
            if len(fields) > 9:
                for name, raw in zip(self.samples, fields[9:], strict=False):
                    sample_fields[name] = raw
            yield {
                "chrom": fields[0],
                "pos": int(fields[1]) if fields[1].isdigit() else 0,
                "id": fields[2],
                "ref": fields[3],
                "alt": fields[4],
                "qual": parse_float(fields[5]),
                "filter": fields[6],
                "info": parse_info(fields[7]),
                "format": fmt,
                "sample_fields": sample_fields,
            }


def parse_ped(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Parse a PED file into a family/sample structure.

    Returns ``{"samples": {sample: {...}}, "families": {family: [samples]}}``.
    Sex: 1=male, 2=female, 0=unknown. Phenotype: 2=affected, 1=unaffected,
    other=unknown.
    """
    samples: dict[str, dict[str, Any]] = {}
    families: dict[str, list[str]] = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            family, sample, father, mother, sex_raw, pheno_raw = parts[:6]
            father = "" if father in {"0", ".", "-9", "NA"} else father
            mother = "" if mother in {"0", ".", "-9", "NA"} else mother
            sex = parse_int(sex_raw) or 0
            pheno = parse_int(pheno_raw)
            if pheno == 2:
                status = "affected"
            elif pheno == 1:
                status = "unaffected"
            else:
                status = "unknown"
            samples[sample] = {
                "family_id": family,
                "sample": sample,
                "father": father,
                "mother": mother,
                "sex": sex,
                "sex_label": {1: "XY", 2: "XX"}.get(sex, "NA"),
                "phenotype": pheno,
                "status": status,
            }
            families.setdefault(family, []).append(sample)
    return {"samples": samples, "families": families}


def sanitize_tsv(value: Any) -> str:
    """Make a value safe for a single TSV cell."""
    if value is None:
        return ""
    text = str(value)
    return text.replace("\t", " ").replace("\n", " ").replace("\r", " ").strip()


def write_tsv(path: str, rows: list[dict[str, Any]], columns: list[str]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wt", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(sanitize_tsv(row.get(col, "")) for col in columns) + "\n")


def write_json(path: str, payload: Any) -> None:
    import json

    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False, sort_keys=False)
        handle.write("\n")

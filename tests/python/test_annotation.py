from __future__ import annotations

from germline_common import extract_annotation, parse_csq_entries, parse_csq_format, select_vep_entry


def test_vep_transcript_selection_prefers_mane_and_canonical() -> None:
    entries = [
        {
            "Allele": "T",
            "Consequence": "stop_gained",
            "Feature": "XM_NONCANONICAL",
            "CANONICAL": "",
            "MANE_SELECT": "",
        },
        {
            "Allele": "T",
            "Consequence": "missense_variant",
            "Feature": "NM_MANE",
            "CANONICAL": "",
            "MANE_SELECT": "NM_MANE.1",
        },
    ]
    assert select_vep_entry(entries, "T")["Feature"] == "NM_MANE"

    canonical_entries = [
        {
            "Allele": "T",
            "Consequence": "stop_gained",
            "Feature": "XM_NONCANONICAL",
            "CANONICAL": "",
            "MANE_SELECT": "",
        },
        {
            "Allele": "T",
            "Consequence": "missense_variant",
            "Feature": "NM_CANONICAL",
            "CANONICAL": "YES",
            "MANE_SELECT": "",
        },
    ]
    assert select_vep_entry(canonical_entries, "T")["Feature"] == "NM_CANONICAL"

    # Without MANE/canonical flags, keep the historical most-severe behavior.
    fallback = [
        {"Allele": "T", "Consequence": "missense_variant", "Feature": "A"},
        {"Allele": "T", "Consequence": "stop_gained", "Feature": "B"},
    ]
    assert select_vep_entry(fallback, "T")["Feature"] == "B"


def test_extract_annotation_includes_transcript_fields() -> None:
    header = (
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
        'Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|BIOTYPE|CANONICAL|MANE_SELECT|HGVSc|HGVSp">'
    )
    fields = parse_csq_format(header)
    assert fields[:5] == ["Allele", "Consequence", "IMPACT", "SYMBOL", "Gene"]
    entries = parse_csq_entries(
        "T|missense_variant|MODERATE|FBN1|ENSG00000166165|NM_000138.4|protein_coding|YES|NM_000138.4|c.5099A>G|p.(Tyr1700Cys)",
        fields,
    )
    annotation = extract_annotation({}, entries[0], "T")
    assert annotation["gene"] == "FBN1"
    assert annotation["transcript"] == "NM_000138.4"
    assert annotation["transcript_biotype"] == "protein_coding"
    assert annotation["mane_select"] == "NM_000138.4"
    assert annotation["canonical"] == "yes"
    assert annotation["hgvsc"] == "c.5099A>G"
    assert annotation["hgvsp"] == "p.(Tyr1700Cys)"


def test_extract_annotation_ignores_gatk_info_af_but_uses_vep_csq_af() -> None:
    # GATK GenotypeGVCFs INFO/AF is the sample allele fraction, not a population frequency.
    annotation = extract_annotation({"AF": "0.5"}, {}, "G")
    assert annotation["gnomad_af"] is None

    # VEP CSQ AF (population frequency) is still honoured.
    annotation = extract_annotation({"AF": "0.5"}, {"AF": "0.002"}, "G")
    assert annotation["gnomad_af"] == 0.002

from __future__ import annotations

import json
from pathlib import Path


def _write_synthetic_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. '
        'Format: Allele|Consequence|IMPACT|SYMBOL|Feature|Existing_variation|gnomAD_AF">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t100\trs1\tA\tG\t100\tPASS\tCSQ=G|missense_variant|MODERATE|GENE1|NM_1|rs1|0.001\tGT\t0/1\t0/0\n"
        "chr1\t200\t.\tA\tC\t100\tPASS\tCSQ=C|missense_variant|MODERATE|GENE1|NM_1||\tGT\t1/1\t0/1\n"
        "chr1\t300\t.\tC\tT\t100\tPASS\tCSQ=T|synonymous_variant|LOW|GENE1|NM_1||0.02\tGT\t0/1\t1/1\n"
        "chr1\t400\t.\tAT\tA\t100\tLowQual\tCSQ=A|frameshift_variant|HIGH|GENE1|NM_1||\tGT\t0/1\t0/0\n"
    )


def test_variant_qc_metrics_and_genotypes(run_script, tmp_path: Path) -> None:
    vcf = tmp_path / "synthetic.vcf"
    _write_synthetic_vcf(vcf)
    outdir = tmp_path / "qc"
    run_script("variant_qc.py", "--vcf", str(vcf), "--outdir", str(outdir), "--prefix", "case")
    payload = json.loads((outdir / "case.variant_qc.json").read_text())
    assert payload["filter_policy"] == "PASS_only"
    assert payload["metrics"]["records_total"] == 4
    assert payload["metrics"]["records_evaluated"] == 3
    assert payload["metrics"]["records_excluded_by_filter"] == 1
    assert payload["metrics"]["snv_count"] == 3
    assert payload["metrics"]["transition_count"] == 2
    assert payload["metrics"]["transversion_count"] == 1
    assert payload["metrics"]["ti_tv_ratio"] == 2.0
    assert payload["metrics"]["indel_count"] == 0
    assert payload["metrics"]["known_count"] == 2
    assert payload["metrics"]["novel_count"] == 1
    assert payload["metrics"]["novel_proportion"] == 0.333333

    s1 = payload["samples"]["S1"]
    assert s1["het"] == 2
    assert s1["hom_alt"] == 1
    assert s1["het_hom_ratio"] == 2.0
    s2 = payload["samples"]["S2"]
    assert s2["het"] == 1
    assert s2["hom_alt"] == 1
    assert s2["het_hom_ratio"] == 1.0

    assert payload["by_consequence"]["missense_variant"] == {
        "total": 2,
        "known": 1,
        "novel": 1,
        "novel_proportion": 0.5,
    }
    assert payload["by_consequence"]["synonymous_variant"]["novel"] == 0
    md = (outdir / "case.variant_qc.md").read_text()
    assert "| ti_tv_ratio | 2.0 |" in md
    assert "| S1 | 2 | 1 |" in md


def test_variant_qc_include_filtered_and_missing_novelty(run_script, tmp_path: Path) -> None:
    vcf = tmp_path / "synthetic.vcf"
    _write_synthetic_vcf(vcf)
    outdir = tmp_path / "qc"
    run_script(
        "variant_qc.py",
        "--vcf",
        str(vcf),
        "--outdir",
        str(outdir),
        "--prefix",
        "all",
        "--include-filtered",
    )
    payload = json.loads((outdir / "all.variant_qc.json").read_text())
    assert payload["filter_policy"] == "all_records"
    assert payload["metrics"]["records_evaluated"] == 4
    assert payload["metrics"]["indel_count"] == 1

    plain = tmp_path / "plain.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t100\t.\tA\tG\t100\tPASS\t.\tGT\t0/1\n"
    )
    run_script("variant_qc.py", "--vcf", str(plain), "--outdir", str(outdir), "--prefix", "plain")
    payload2 = json.loads((outdir / "plain.variant_qc.json").read_text())
    assert payload2["known_annotation_available"] is False
    assert payload2["metrics"]["novel_proportion"] is None
    assert any("No rsID/Existing_variation" in note for note in payload2["notes"])

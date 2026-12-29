from __future__ import annotations

import csv
import json
from pathlib import Path


def _read_rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_demo_family_filter(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "filter"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(fixtures / "demo.vcf"),
        "--ped",
        str(fixtures / "demo.ped"),
        "--panel",
        str(fixtures / "panel.txt"),
        "--outdir",
        str(outdir),
    )
    rows = _read_rows(outdir / "clinical.clinical_candidates.tsv")
    by_pos = {(r["CHROM"], r["POS"]): r for r in rows}
    assert len(rows) == 7
    assert "TRANSCRIPT" in rows[0]
    assert "MANE_SELECT" in rows[0]

    de_novo = by_pos[("chr1", "10000")]
    assert de_novo["INHERITANCE_CLASS"] == "de_novo"
    assert de_novo["DE_NOVO"] == "true"
    assert de_novo["SEGREGATION_SUPPORT"] == "true"
    assert de_novo["GENE"] == "GENE_DE_NOVO"

    ar = by_pos[("chr2", "20000")]
    assert ar["INHERITANCE_CLASS"] == "autosomal_recessive_homozygous"
    assert ar["RECESSIVE_CANDIDATE"] == "true"

    compound_a = by_pos[("chr3", "30000")]
    compound_b = by_pos[("chr3", "30500")]
    assert compound_a["INHERITANCE_CLASS"] == "compound_het_biparental"
    assert compound_b["INHERITANCE_CLASS"] == "compound_het_biparental"
    assert compound_a["COMPOUND_HET"] == "true"
    assert compound_a["SEGREGATION_SUPPORT"] == "true"
    assert compound_a["INHERITANCE_SOURCE"] == "maternal"
    assert compound_b["INHERITANCE_SOURCE"] == "paternal"

    xl = by_pos[("chrX", "60000")]
    assert xl["INHERITANCE_CLASS"] == "x_linked_maternal_carrier"
    assert xl["HGVSP"] == "p.Arg200Ter"

    dom = by_pos[("chr5", "50000")]
    assert dom["INHERITANCE_CLASS"] == "inherited_unaffected_parent"
    assert dom["SEGREGATION_SUPPORT"] == "false"

    # Excluded variants must be counted in the summary.
    summary = json.loads((outdir / "clinical.filter_summary.json").read_text())
    assert summary["exclusions"] == {
        "common_variant": 1,
        "consequence_excluded": 1,
        "filtered_out": 1,
        "not_in_panel": 1,
    }
    assert ("chr4", "40000") not in by_pos  # common gnomAD AF
    assert ("chr6", "60000") not in by_pos  # synonymous
    assert ("chr8", "80000") not in by_pos  # LowQual FILTER
    assert ("chr9", "90000") not in by_pos  # off-panel


def test_keep_synonymous_and_allow_filtered(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "filter"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(fixtures / "demo.vcf"),
        "--ped",
        str(fixtures / "demo.ped"),
        "--panel",
        str(fixtures / "panel.txt"),
        "--keep-synonymous",
        "--allow-filtered",
        "--outdir",
        str(outdir),
    )
    rows = _read_rows(outdir / "clinical.clinical_candidates.tsv")
    positions = {(r["CHROM"], r["POS"]) for r in rows}
    assert ("chr6", "60000") in positions
    assert ("chr8", "80000") in positions
    assert len(rows) == 9


def test_de_novo_quality_filter(run_script, tmp_path: Path) -> None:
    vcf = tmp_path / "trio.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene">\n'
        '##INFO=<ID=CONSEQUENCE,Number=1,Type=String,Description="Consequence">\n'
        '##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description="gnomAD AF">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\tFATHER\tMOTHER\n"
        "chr1\t100\t.\tA\tG\t100\tPASS\tGENE=G1;CONSEQUENCE=missense_variant;GNOMAD_AF=0.0001\t"
        "GT:AD:DP:GQ\t0/1:20,20:40:99\t0/0:30,0:30:99\t0/0:30,0:30:99\n"
        "chr1\t200\t.\tC\tT\t100\tPASS\tGENE=G1;CONSEQUENCE=missense_variant;GNOMAD_AF=0.0001\t"
        "GT:AD:DP:GQ\t0/1:4,16:20:99\t0/0:30,0:30:99\t0/0:30,0:30:99\n"
        "chr1\t300\t.\tG\tA\t100\tPASS\tGENE=G1;CONSEQUENCE=missense_variant;GNOMAD_AF=0.0001\t"
        "GT:AD:DP:GQ\t0/1:20,20:40:99\t0/0:28,2:30:99\t0/0:30,0:30:99\n"
        "chr1\t400\t.\tT\tC\t100\tPASS\tGENE=G1;CONSEQUENCE=missense_variant;GNOMAD_AF=0.0001\t"
        "GT:AD:DP:GQ\t0/1:20,20:40:99\t0/0:30,0:30:10\t0/0:30,0:30:99\n"
    )
    ped = tmp_path / "trio.ped"
    ped.write_text(
        "FAM1\tCHILD\tFATHER\tMOTHER\t1\t2\n"
        "FAM1\tFATHER\t0\t0\t1\t1\n"
        "FAM1\tMOTHER\t0\t0\t2\t1\n"
    )

    outdir = tmp_path / "filter"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(vcf),
        "--ped",
        str(ped),
        "--outdir",
        str(outdir),
    )
    rows = _read_rows(outdir / "clinical.clinical_candidates.tsv")
    assert len(rows) == 1
    assert rows[0]["POS"] == "100"
    assert rows[0]["DE_NOVO_QUALITY"] == "pass"
    summary = json.loads((outdir / "clinical.filter_summary.json").read_text())
    assert summary["exclusions"]["de_novo_qc_failed"] == 3
    assert summary["de_novo_quality"] == {"pass": 1, "fail": 3}

    keep_dir = tmp_path / "filter_keep"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(vcf),
        "--ped",
        str(ped),
        "--keep-de-novo-failed",
        "--outdir",
        str(keep_dir),
    )
    rows_kept = _read_rows(keep_dir / "clinical.clinical_candidates.tsv")
    assert len(rows_kept) == 4
    failed = [row for row in rows_kept if row["DE_NOVO_QUALITY"] == "fail"]
    assert len(failed) == 3
    assert all("de_novo_qc_fail" in row["FLAGS"] for row in failed)
    notes_by_pos = {row["POS"]: row["DE_NOVO_QC_NOTES"] for row in failed}
    assert "child_ab=" in notes_by_pos["200"]
    assert "father_alt_reads=2" in notes_by_pos["300"]
    assert "father_gq=10" in notes_by_pos["400"]


def test_no_ped_treats_samples_as_singletons(fixtures: Path, run_script, tmp_path: Path) -> None:
    outdir = tmp_path / "filter"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(fixtures / "demo.vcf"),
        "--panel",
        str(fixtures / "panel.txt"),
        "--outdir",
        str(outdir),
    )
    rows = _read_rows(outdir / "clinical.clinical_candidates.tsv")
    # Without a PED every VCF sample is evaluated as an affected singleton, so
    # a variant is reported once per carrier sample rather than once per family.
    assert len(rows) == 13
    classes = {r["INHERITANCE_CLASS"] for r in rows}
    assert classes <= {"singleton_het", "homozygous_no_parental_data", "compound_het_unphased"}
    child_de_novo = next(
        r for r in rows if r["CHROM"] == "chr1" and r["AFFECTED_SAMPLES"] == "CHILD"
    )
    assert child_de_novo["INHERITANCE_CLASS"] == "singleton_het"
    assert child_de_novo["SEGREGATION_SUPPORT"] == "false"
    # Allele is also reported for the heterozygous mother when PED is absent.
    mother_carrier = next(
        r for r in rows if r["CHROM"] == "chr5" and r["AFFECTED_SAMPLES"] == "MOTHER"
    )
    assert mother_carrier["INHERITANCE_CLASS"] == "singleton_het"
    summary = json.loads((outdir / "clinical.filter_summary.json").read_text())
    assert any("treated as affected singletons" in note for note in summary["family_notes"])

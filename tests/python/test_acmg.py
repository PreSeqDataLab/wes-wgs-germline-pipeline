from __future__ import annotations

import csv
import json
from pathlib import Path


def _run_filter_and_acmg(fixtures: Path, run_script, tmp_path: Path, acmg_extra: list[str] | None = None):
    filter_dir = tmp_path / "filter"
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(fixtures / "demo.vcf"),
        "--ped",
        str(fixtures / "demo.ped"),
        "--panel",
        str(fixtures / "panel.txt"),
        "--outdir",
        str(filter_dir),
    )
    acmg_dir = tmp_path / "acmg"
    args = [
        "acmg_classify.py",
        "--variants",
        str(filter_dir / "clinical.clinical_candidates.tsv"),
        "--outdir",
        str(acmg_dir),
        *(acmg_extra or []),
    ]
    run_script(*args)
    with open(acmg_dir / "clinical.acmg_variants.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return rows, acmg_dir


def test_acmg_classes_with_constraint(fixtures: Path, run_script, tmp_path: Path) -> None:
    rows, acmg_dir = _run_filter_and_acmg(
        fixtures, run_script, tmp_path, ["--constraint", str(fixtures / "constraint.tsv")]
    )
    by_gene = {}
    for row in rows:
        by_gene.setdefault(row["GENE"], []).append(row)
    assert by_gene["GENE_DE_NOVO"][0]["ACMG_CLASS"] == "Pathogenic"
    assert "PVS1" in by_gene["GENE_DE_NOVO"][0]["ACMG_EVIDENCE"]
    assert "PM6" in by_gene["GENE_DE_NOVO"][0]["ACMG_EVIDENCE"]
    assert by_gene["GENE_AR"][0]["ACMG_CLASS"] == "Pathogenic"
    assert by_gene["GENE_XL"][0]["ACMG_CLASS"] == "Pathogenic"
    assert by_gene["GENE_INFRAME"][0]["ACMG_CLASS"] == "Uncertain significance"
    assert by_gene["GENE_INFRAME"][0]["ACMG_EVIDENCE"] == "PM6"
    for row in by_gene["GENE_CH"]:
        assert row["ACMG_CLASS"] == "Uncertain significance"
        assert "PM2" in row["ACMG_EVIDENCE"]
        assert "PP3" in row["ACMG_EVIDENCE"]
    assert by_gene["GENE_DOM"][0]["ACMG_CLASS"] == "Uncertain significance"
    assert [row["PRIORITY_RANK"] for row in rows] == [str(i) for i in range(1, len(rows) + 1)]
    summary = json.loads((acmg_dir / "clinical.acmg_summary.json").read_text())
    assert summary["class_counts"]["Pathogenic"] == 3
    assert "NOT a clinical" in summary["disclaimer"]


def test_confirmed_parentage_switches_pm6_to_ps2(fixtures: Path, run_script, tmp_path: Path) -> None:
    rows, _ = _run_filter_and_acmg(
        fixtures,
        run_script,
        tmp_path,
        ["--constraint", str(fixtures / "constraint.tsv"), "--confirmed-parentage"],
    )
    de_novo = next(r for r in rows if r["GENE"] == "GENE_DE_NOVO")
    assert "PS2" in de_novo["ACMG_EVIDENCE"]
    assert "PM6" not in de_novo["ACMG_EVIDENCE"]


def test_without_constraint_pvs1_not_applied(fixtures: Path, run_script, tmp_path: Path) -> None:
    rows, _ = _run_filter_and_acmg(fixtures, run_script, tmp_path, [])
    de_novo = next(r for r in rows if r["GENE"] == "GENE_DE_NOVO")
    assert "PVS1" not in de_novo["ACMG_EVIDENCE"]
    assert "PVS1 not applied" in de_novo["ACMG_NOTES"]
    assert de_novo["ACMG_CLASS"] == "Uncertain significance"

from __future__ import annotations

import json
from pathlib import Path


def _prepare_demo(fixtures: Path, run_script, tmp_path: Path) -> Path:
    out = tmp_path / "demo"
    run_script(
        "validate_samplesheet.py",
        "--input",
        str(fixtures / "demo_samplesheet.csv"),
        "--outdir",
        str(out),
        "--assay",
        "wes",
        "--target-bed",
        str(fixtures / "targets.bed"),
    )
    run_script(
        "family_inheritance_filter.py",
        "--vcf",
        str(fixtures / "demo.vcf"),
        "--ped",
        str(fixtures / "demo.ped"),
        "--panel",
        str(fixtures / "panel.txt"),
        "--outdir",
        str(out),
    )
    run_script(
        "acmg_classify.py",
        "--variants",
        str(out / "clinical.clinical_candidates.tsv"),
        "--constraint",
        str(fixtures / "constraint.tsv"),
        "--outdir",
        str(out),
    )
    for sample in ("CHILD", "MOTHER", "FATHER"):
        run_script(
            "coverage_qc.py",
            "--sample",
            sample,
            "--assay",
            "wes",
            "--mosdepth-summary",
            str(fixtures / "wes_summary.txt"),
            "--regions",
            str(fixtures / "wes_regions.bed.gz"),
            "--hsmetrics",
            str(fixtures / f"hsmetrics_{sample}.txt"),
            "--outdir",
            str(out),
        )
    return out


def test_full_report_generation_and_escaping(fixtures: Path, run_script, tmp_path: Path) -> None:
    out = _prepare_demo(fixtures, run_script, tmp_path)
    report_dir = tmp_path / "report"
    run_script(
        "clinical_report.py",
        "--acmg-tsv",
        str(out / "clinical.acmg_variants.tsv"),
        "--outdir",
        str(report_dir),
        "--samplesheet",
        str(out / "validated_samplesheet.csv"),
        "--ped",
        str(out / "family.ped"),
        "--filter-summary",
        str(out / "clinical.filter_summary.json"),
        "--acmg-summary",
        str(out / "clinical.acmg_summary.json"),
        "--coverage-json",
        str(out / "CHILD.coverage_qc.json"),
        "--coverage-json",
        str(out / "MOTHER.coverage_qc.json"),
        "--coverage-json",
        str(out / "FATHER.coverage_qc.json"),
        "--assay",
        "wes",
        "--demo",
        "--generated-at",
        "2026-12-23T00:00:00+00:00",
    )
    html_text = (report_dir / "clinical.report.html").read_text()
    md_text = (report_dir / "clinical.report.md").read_text()
    payload = json.loads((report_dir / "clinical.report_data.json").read_text())
    assert "SIMULATED DATA" in html_text
    assert "SIMULATED DATA" in md_text
    assert "GENE_DE_NOVO" in html_text
    assert "GENE_DE_NOVO" in md_text
    assert "chr1:10000 A&gt;G" in html_text
    assert "chr1:10000 A&amp;gt;G" not in html_text
    assert "Pathogenic" in html_text
    assert "status-fail" in html_text
    assert payload["n_samples"] == 3
    assert payload["n_families"] == 1
    assert "upstream" not in payload["provenance"]
    for text in (html_text, md_text, json.dumps(payload)):
        assert "sarek" not in text.lower()
        assert "raredisease" not in text.lower()
    assert payload["acmg_summary"]["class_counts"]["Pathogenic"] == 3
    assert payload["coverage_status_counts"] == {"pass": 2, "fail": 1}
    assert payload["disclaimer"].startswith("This report is generated")


def test_report_escapes_malicious_fields(run_script, tmp_path: Path) -> None:
    malicious_tsv = tmp_path / "malicious.tsv"
    columns = [
        "CHROM", "POS", "REF", "ALT", "GENE", "CONSEQUENCE", "HGVSP", "GNOMAD_AF",
        "CLINVAR_SIG", "INHERITANCE_CLASS", "ACMG_CLASS", "ACMG_EVIDENCE", "ACMG_NOTES",
        "NOTES", "PRIORITY_RANK", "FAMILY_AFFECTED_COUNT",
    ]
    row = {
        "CHROM": "chr1", "POS": "100", "REF": "A", "ALT": "G",
        "GENE": "<script>alert(1)</script>", "CONSEQUENCE": "stop_gained", "HGVSP": "p.X",
        "GNOMAD_AF": "0.0001", "CLINVAR_SIG": "<img src=x onerror=alert(2)>",
        "INHERITANCE_CLASS": "de_novo", "ACMG_CLASS": "Likely Pathogenic",
        "ACMG_EVIDENCE": "PVS1,PM2", "ACMG_NOTES": "<b>note</b>", "NOTES": "x",
        "PRIORITY_RANK": "1", "FAMILY_AFFECTED_COUNT": "1",
    }
    malicious_tsv.write_text("\t".join(columns) + "\n" + "\t".join(row[c] for c in columns) + "\n")
    report_dir = tmp_path / "report"
    run_script(
        "clinical_report.py",
        "--acmg-tsv",
        str(malicious_tsv),
        "--outdir",
        str(report_dir),
        "--assay",
        "wes",
    )
    html_text = (report_dir / "clinical.report.html").read_text()
    assert "<script>alert(1)</script>" not in html_text
    assert "<img src=x onerror=alert(2)>" not in html_text
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in html_text
    assert "&lt;img src=x onerror=alert(2)&gt;" in html_text

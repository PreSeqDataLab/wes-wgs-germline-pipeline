#!/usr/bin/env python3
"""Report versions pinned in the Pixi pipeline environment and nf-core modules.

The container/conda environment declared by each nf-core module is the
authoritative runtime environment for that module. The Pixi `pipeline`
environment is used for local development, smoke tests and nf-test. This
script makes version drift visible and, with ``--strict``, fails when a new
unexpected mismatch is introduced.

Known, intentionally tracked differences are listed in ``KNOWN_DRIFT`` and
documented in ``source/docs_backup/TOOL_VERSIONS.md``. Update both when aligning versions.
"""

from __future__ import annotations

import argparse
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Pixi package name -> (display name, nf-core module directory).
TOOL_MODULES: dict[str, tuple[str, str]] = {
    "fastqc": ("fastqc", "fastqc"),
    "fastp": ("fastp", "fastp"),
    "bwa": ("bwa", "bwa/mem"),
    "bwa-mem2": ("bwa-mem2", "bwamem2/mem"),
    "gatk4": ("gatk4", "gatk4/haplotypecaller"),
    "bcftools": ("bcftools", "bcftools/norm"),
    "htslib": ("htslib", "bcftools/norm"),
    "mosdepth": ("mosdepth", "mosdepth"),
    "multiqc": ("multiqc", "multiqc"),
    "picard": ("picard", "picard/collecthsmetrics"),
    "samtools": ("samtools", "samtools"),
}

# Pixi reports multiple nf-core modules that pin the same package; keep the
# first matching module for single-package tools.
MULTI_MODULE_SAMTOOLS = (
    "bwa/mem",
    "gatk4/markduplicates",
    "gatk4/applybqsr",
)

MULTI_MODULE_GATK4 = (
    "gatk4/haplotypecaller",
    "gatk4/variantfiltration",
)

# Conda package name(s) used inside nf-core environment.yml when they differ.
CONDA_PACKAGE_ALIASES: dict[str, tuple[str, ...]] = {
    "gatk4": ("gatk4-lite", "gatk4"),
}

# Expected differences at the time this table was introduced (2026-12-25).
KNOWN_DRIFT: set[tuple[str, str, str]] = {
    ("fastp", "1.3.7", "1.1.0"),
    ("gatk4", "4.6.2.0", "4.7.0.0"),
    ("bcftools", "1.24", "1.23.1"),
    ("samtools", "1.23.1", "1.22.1"),
    ("samtools", "1.23.1", "1.24"),
}


def pixi_versions() -> dict[str, str]:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text())
    deps = data["tool"]["pixi"]["feature"]["pipeline"]["dependencies"]
    return {name: version.lstrip("=") for name, version in deps.items() if isinstance(version, str)}


def module_versions(module_dir: str, conda_names: tuple[str, ...]) -> list[str]:
    env_file = ROOT / "modules" / "nf-core" / module_dir / "environment.yml"
    if not env_file.exists():
        return []
    versions: set[str] = set()
    env_text = env_file.read_text()
    for conda_name in conda_names:
        pattern = re.compile(rf"-\s+(?:bioconda::|conda-forge::)?{re.escape(conda_name)}=([^\s#]+)")
        versions.update(pattern.findall(env_text))
    return sorted(versions)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict", action="store_true", help="Fail on any mismatch not listed in KNOWN_DRIFT")
    args = parser.parse_args()

    pixi = pixi_versions()
    rows: list[tuple[str, str, str, str, str]] = []
    unexpected: list[tuple[str, str, str]] = []

    for package, (display, module_dir) in TOOL_MODULES.items():
        if package not in pixi:
            continue
        pixi_version = pixi[package]
        conda_names = CONDA_PACKAGE_ALIASES.get(package, (package,))

        if package == "samtools":
            module_dirs = MULTI_MODULE_SAMTOOLS
        elif package == "gatk4":
            module_dirs = MULTI_MODULE_GATK4
        else:
            module_dirs = (module_dir,)

        module_versions_found: set[str] = set()
        for directory in module_dirs:
            module_versions_found.update(module_versions(directory, conda_names))

        if not module_versions_found:
            rows.append((display, pixi_version, "not pinned", "unknown", ",".join(module_dirs)))
            continue

        module_text = ", ".join(sorted(module_versions_found))
        mismatches = [version for version in sorted(module_versions_found) if version != pixi_version]
        status = "match" if not mismatches else "drift"
        rows.append((display, pixi_version, module_text, status, ",".join(module_dirs)))

        for module_version in mismatches:
            entry = (display, pixi_version, module_version)
            if entry not in KNOWN_DRIFT:
                unexpected.append(entry)

    print("| Tool | Pixi pipeline | nf-core module environment | Status | Module(s) |")
    print("| --- | --- | --- | --- | --- |")
    for row in rows:
        print(f"| {row[0]} | {row[1]} | {row[2]} | {row[3]} | {row[4]} |")

    print()
    declared = sorted(KNOWN_DRIFT)
    print(f"Documented known drift entries: {len(declared)}")
    for tool, pixi_version, module_version in declared:
        print(f"- {tool}: Pixi {pixi_version} vs module {module_version}")

    if unexpected:
        print()
        print("Unexpected version drift:", file=sys.stderr)
        for tool, pixi_version, module_version in unexpected:
            print(f"- {tool}: Pixi {pixi_version} vs module {module_version}", file=sys.stderr)
        if args.strict:
            return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

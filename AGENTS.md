# WES/WGS Germline Pipeline Agent Guidelines

This document provides project-specific instructions and architectural context for agents working on the `wes-wgs-germline-pipeline` codebase.

本文件为开发人员与 Agent 提供了针对 `wes-wgs-germline-pipeline` 项目的具体指导和架构背景信息（结构参考 NIPT 项目的 `AGENTS.md`）。

## Project Overview（项目概览）

`wes-wgs-germline-pipeline` 是一个面向临床遗传病检测的 **Nextflow DSL2 胚系 WES/WGS 分析流程**。流程复用 nf-core（sarek/raredisease）的成熟模块，并在其之上补齐 WES 靶向覆盖 QC、家系遗传模式过滤、ACMG 风格分级与可审计报告等临床解读层。

### Core Stack（核心技术栈）

- **Workflow:** Nextflow DSL2 (`>=24.10`)
- **Language:** Python 3.12+（临床解读层脚本仅用标准库）；Shell（辅助脚本）
- **Bioinformatics modules:** nf-core modules（fastqc, fastp, bwa/mem, gatk4/markduplicates, gatk4/haplotypecaller, gatk4/genomicsdbimport, gatk4/genotypegvcfs, gatk4/variantfiltration, bcftools/norm, ensemblvep/vep, mosdepth, multiqc, manta/germline, peddy, picard/collecthsmetrics, tabix/tabix）及自研 local modules
- **Environment & Dependency Management:** [Pixi](https://pixi.sh)（配置位于 `pyproject.toml` 的 `[tool.pixi.*]`）
- **Linting / Formatting:** Ruff、Prek（pre-commit hooks）
- **Testing:** Pytest（`tests/python/`，共 32 项单元测试）+ nf-test（`tests/nextflow/` 与各 local module/subworkflow 的 `tests/`）
- **Docs:** VitePress 文档站点（`source/docs/`，本地维护，不纳入 Git；配套 Node.js 工具位于 `source/docs_tooling/`）

## Architectural Context（架构背景）

### Pipeline Modes（运行模式）

1. **`--step predict`（默认，当前唯一模式）：** 从 FASTQ samplesheet 开始的完整流程：输入校验 → FastQC/fastp → BWA-MEM → MarkDuplicates → Mosdepth/（WES）Picard HsMetrics → HaplotypeCaller GVCF → GenomicsDBImport → GenotypeGVCFs → bcftools norm → 可选 VEP → 临床解读/报告 → MultiQC；可选 `--run_sv` 运行 Manta + `SV_QC`。
2. 预比对 BAM/CRAM 与已注释 VCF 入口已移除；后续阶段化重构时再重新设计。

### Key Files（核心文件）

- `main.nf`：入口，调用 `workflows/germline_wes_wgs.nf`。
- `workflows/germline_wes_wgs.nf`：协调各子流程、可选分支（VEP、SV、Peddy、临床解读）。
- `subworkflows/local/`：`input_check`、`alignment_qc`、`germline_calling`、`clinical_interpretation`。
- `modules/nf-core/`：未修改的 nf-core 模块（保留 `environment.yml`、许可证与来源记录）。
- `modules/local/`：自研 local 模块（`validate_samplesheet`、`coverage_qc`、`genome_bed`、`family_inheritance_filter`、`acmg_classify`、`variant_qc`、`sv_qc`、`clinical_report`）。
- `bin/`：Python 临床层脚本（纯标准库）与 `parse_happy_summary.py`、`genome_bed.py` 等。
- `conf/modules.config`、`conf/base.config`、`nextflow.config`：参数、资源、容器与输出配置。
- `tests/`：pytest 单元测试与合成 fixtures；`examples/`、`scripts/`：示例与验证脚本。
- `source/docs_backup/ENGINEERING_ROADMAP.md`：工程化差距分析与优化计划；`source/docs_backup/TOOL_VERSIONS.md`：Pixi 与模块容器版本基线对照；`scripts/check_tool_versions.py` 用于版本漂移检查。
- `source/docs/`：VitePress 构建的《Computational Exome and Genome Analysis》中文精简库站点源码（本地维护，不纳入 Git）。
- `source/docs_backup/`：原项目架构、方法、验证、基准、演示文档备份。
- `test_data/`：本地测试数据（`raw_data/` 与 `results/`），不纳入 Git。

## Development Workflow（开发流程）

### Pixi Tasks（Pixi 任务）

请在所有标准开发任务中使用 `pixi run` 以确保环境的一致性：

- `pixi run lint`：使用 Ruff 检查 `bin/` 与 `tests/` 代码质量。
- `pixi run format`：使用 Ruff 格式化 `bin/` 与 `tests/`。
- `pixi run test`：运行 pytest 测试套件。
- `pixi run hooks`：运行提交前钩子（由 `prek` 管理）。
- `pixi run nextflow-lint`：运行 `nextflow lint .`。
- `pixi run nextflow-test`：运行合成数据解读层冒烟测试（`-profile test`）。
- `pixi run nf-test`：运行 nf-test Nextflow 测试（workflow、local subworkflow 与 local module；CI 使用 `--ci` 检查快照）。
- `pixi run check-versions`：对比 Pixi 与 nf-core 模块环境中的工具版本（`--strict` 检查新增漂移）。

### Code Style（代码风格）

- 请遵循 `pyproject.toml` 中的 Ruff 配置（line-length 115，target-version py312）。
- 导入排序由 Ruff 自动处理；提交前请运行 `pixi run lint` / `pixi run format`。
- 类型标注：请使用尽可能详细的类型标注。
- 不要修改 `modules/nf-core/` 中的上游模块实现；如需升级，请记录来源与版本 provenance。

### Testing Guidelines（测试指南）

- **Contract Tests：** 当新增功能改变数据的存储或处理方式时，更新 `tests/` 中的 contract tests。
- **Functional Tests：** 力争对计算逻辑（家系过滤、ACMG 规则、覆盖度 QC、报告转义等）实现高覆盖率。
- **Nextflow Tests：** 修改 workflow、subworkflow 或 local module 后，运行 `pixi run nf-test`（或对应测试文件）；新增 Nextflow 脚本时同步补充 nf-test。
- 真实数据验证请保留命令、指标与诚实边界说明，不宣称临床验证。

## Agent Specific Instructions（Agent 专属说明）

- **Environment Awareness：** 如果存在对应的 pixi task，始终优先使用 `pixi run <command>`，而不是直接执行。
- **Surgical Updates：** 修复 bug 时，优先进行小范围、有针对性的改动，并添加相应的 test case。
- **Documentation：** 如果改动影响整体架构或开发工作流，请更新本文档、`README.md` 与相关 `source/docs/` 页面。
- **Data Hygiene：** `test_data/`、`results/`、`work/`、`.nextflow/` 等大体积或运行产物目录不得提交到 Git。

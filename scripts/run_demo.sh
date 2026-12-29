#!/usr/bin/env bash
set -euo pipefail

# 使用 tiny_wgs 合成数据运行 predict 完整流程（需要 Pixi pipeline 环境中的生信工具）。
# 用法：bash scripts/run_demo.sh [额外 nextflow 参数...]
cd "$(dirname "$0")/.."
outdir="${OUTDIR:-results/demo}"
nextflow run . -profile test --outdir "${outdir}" "$@"
echo "Demo report: ${outdir}/clinical/report/clinical.report.html"

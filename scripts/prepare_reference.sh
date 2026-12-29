#!/usr/bin/env bash
set -euo pipefail

# 准备完整运行所需的 GRCh38 参考索引。
# 需要：samtools、bwa、gatk4（CreateSequenceDictionary）
#
# 用法：
#   bash scripts/prepare_reference.sh REF_FASTA OUTDIR
#
# 输出：
#   OUTDIR/REF_FASTA.fai
#   OUTDIR/REF_FASTA.dict
#   OUTDIR/bwa_index/*.{amb,ann,bwt,pac,sa}
#
# 备注：脚本不下载参考文件；请先将 GRCh38 解压并以 .fa/.fasta 结尾命名。

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 REF_FASTA OUTDIR" >&2
    exit 1
fi

fasta="$1"
outdir="$2"

[[ -f "${fasta}" ]] || { echo "ERROR: FASTA not found: ${fasta}" >&2; exit 1; }

for tool in samtools bwa gatk; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "ERROR: required tool not found in PATH: ${tool}" >&2
        exit 1
    fi
done

mkdir -p "${outdir}/bwa_index"

if [[ ! -s "${fasta}.fai" ]]; then
    echo "[1/3] samtools faidx ${fasta}"
    samtools faidx "${fasta}"
else
    echo "[1/3] FASTA index exists: ${fasta}.fai"
fi

dict="${fasta%.*}.dict"
if [[ ! -s "${dict}" ]]; then
    echo "[2/3] gatk CreateSequenceDictionary -> ${dict}"
    gatk CreateSequenceDictionary -R "${fasta}" -O "${dict}"
else
    echo "[2/3] sequence dictionary exists: ${dict}"
fi

prefix="${outdir}/bwa_index/$(basename "${fasta%.*}")"
if [[ ! -s "${prefix}.amb" ]]; then
    echo "[3/3] bwa index -p ${prefix} ${fasta}"
    bwa index -p "${prefix}" "${fasta}"
else
    echo "[3/3] BWA index exists: ${prefix}.amb"
fi

cat <<EOF

Reference preparation complete. Use these parameters:
  --fasta      ${fasta}
  --fai        ${fasta}.fai
  --dict       ${dict}
  --bwa_index  ${outdir}/bwa_index
EOF

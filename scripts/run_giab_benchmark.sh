#!/usr/bin/env bash
set -euo pipefail

# NOTE: this benchmark relies on the pre-aligned BAM/CRAM entry mode
# (previously --step call), which was removed in the predict-only refactor.
# It will be re-enabled when staged conversion/prediction modes are reintroduced.
echo "ERROR: run_giab_benchmark.sh is temporarily disabled; pre-aligned BAM/CRAM input is not yet available in --step predict." >&2
exit 1

# Reproducible regional GIAB germline benchmark using the new pipeline call mode.
#
# Required environment variables:
#   ALIGNMENT           pre-aligned BAM or CRAM (e.g. NA12878 chr20 BAM)
#   ALIGNMENT_INDEX     .bai or .crai
#   REF_DIR             directory containing FASTA, .fai and .dict
#   INTERVALS           BED or interval_list restricting calling/benchmark (e.g. chr20)
#   TRUTH_VCF           GIAB benchmark truth VCF (bgzipped + tabix indexed)
#   BED                 GIAB high-confidence BED (same contigs as INTERVALS)
#   OUTDIR              output directory
#
# Optional:
#   SAMPLE_ID           sample ID (default: NA12878)
#   ASSAY               wes|wgs (default: wgs)
#   CPUS                GATK HaplotypeCaller CPUs (default: 32)
#   HAPPY               hap.py executable (default: hap.py in PATH)
#   FASTA_NAME          FASTA filename inside REF_DIR (default: Homo_sapiens_assembly38.fasta)
#   FAI_NAME            FAI filename inside REF_DIR (default: ${FASTA_NAME}.fai)
#   DICT_NAME           dict filename inside REF_DIR (default: ${FASTA_NAME%.*}.dict)
#
# Example:
#   PATH=/path/to/hap.py-env/bin:$PATH \
#   ALIGNMENT=/path/to/NA12878.chr20.bam ALIGNMENT_INDEX=/path/to/NA12878.chr20.bam.bai \
#   REF_DIR=/path/to/reference/GRCh38 INTERVALS=/path/to/regions/chr20.interval_list \
#   TRUTH_VCF=/path/to/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
#   BED=/path/to/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed \
#   OUTDIR=/path/to/results/NA12878_chr20 \
#   bash scripts/run_giab_benchmark.sh

require_var() {
    local name="$1"
    if [[ -z "${!name:-}" ]]; then
        echo "ERROR: required environment variable ${name} is not set" >&2
        exit 1
    fi
}

for v in ALIGNMENT ALIGNMENT_INDEX REF_DIR INTERVALS TRUTH_VCF BED OUTDIR; do
    require_var "$v"
done

SAMPLE_ID="${SAMPLE_ID:-NA12878}"
ASSAY="${ASSAY:-wgs}"
CPUS="${CPUS:-32}"
HAPPY="${HAPPY:-hap.py}"
FASTA_NAME="${FASTA_NAME:-Homo_sapiens_assembly38.fasta}"
FAI_NAME="${FAI_NAME:-${FASTA_NAME}.fai}"
DICT_NAME="${DICT_NAME:-${FASTA_NAME%.*}.dict}"

FASTA="${REF_DIR}/${FASTA_NAME}"
FAI="${REF_DIR}/${FAI_NAME}"
DICT="${REF_DIR}/${DICT_NAME}"

for f in "${ALIGNMENT}" "${ALIGNMENT_INDEX}" "${FASTA}" "${FAI}" "${DICT}" "${INTERVALS}" "${TRUTH_VCF}" "${BED}"; do
    [[ -s "${f}" ]] || { echo "ERROR: file not found or empty: ${f}" >&2; exit 1; }
done

mkdir -p "${OUTDIR}"

cat > "${OUTDIR}/benchmark_resources.config" <<EOF
process {
    withName: '.*:GATK4_HAPLOTYPECALLER' {
        cpus = ${CPUS}
        memory = '${GATK_MEMORY:-40 GB}'
        time = '12h'
    }
    withName: '.*:GATK4_GENOMICSDBIMPORT' { cpus = 8; memory = '16 GB'; time = '4h' }
    withName: '.*:GATK4_GENOTYPEGVCFS'    { cpus = 16; memory = '32 GB'; time = '4h' }
    withName: '.*:BCFTOOLS_NORM'          { cpus = 8; memory = '8 GB'; time = '2h' }
    withName: '.*:TABIX_TABIX'            { cpus = 4; memory = '4 GB'; time = '1h' }
}
EOF

nextflow run . \
    --step call \
    --input_alignment "${ALIGNMENT}" \
    --input_alignment_index "${ALIGNMENT_INDEX}" \
    --sample_id "${SAMPLE_ID}" \
    --assay "${ASSAY}" \
    --fasta "${FASTA}" \
    --fai "${FAI}" \
    --dict "${DICT}" \
    --intervals "${INTERVALS}" \
    --skip_vep --skip_clinical \
    --outdir "${OUTDIR}/results" \
    -w "${OUTDIR}/work/chr20" \
    -c "${OUTDIR}/benchmark_resources.config" \
    -resume

QUERY="${OUTDIR}/results/variants/normalized/joint_germline.norm.vcf.gz"
[[ -s "${QUERY}" ]] || { echo "ERROR: expected query VCF missing: ${QUERY}" >&2; exit 1; }

mkdir -p "${OUTDIR}/benchmark"
HAPPY="${HAPPY}" PATH="$(dirname "$(command -v "${HAPPY}")"):${PATH}" \
    "${HAPPY}" "${TRUTH_VCF}" "${QUERY}" \
    -f "${BED}" -r "${FASTA}" \
    -o "${OUTDIR}/benchmark/happy" \
    --threads 4 2>&1 | tee "${OUTDIR}/benchmark/happy.log"

python3 bin/parse_happy_summary.py \
    --summary "${OUTDIR}/benchmark/happy.summary.csv" \
    --outdir "${OUTDIR}/benchmark" \
    --prefix "${SAMPLE_ID}" \
    --filter PASS

echo "Benchmark outputs written under ${OUTDIR}/benchmark"

//
// Validate the samplesheet, emit a canonical per-sample reads channel and
// the generated family PED.
//

include { VALIDATE_SAMPLESHEET } from '../../../modules/local/validate_samplesheet/main'

workflow INPUT_CHECK {
    take:
    samplesheet
    assay
    target_bed

    main:
    VALIDATE_SAMPLESHEET(samplesheet, assay, target_bed)

    ch_reads = VALIDATE_SAMPLESHEET.out.samplesheet
        .splitCsv(header: true)
        .map { row ->
            if (!row.fastq_1 || !row.fastq_2) {
                error("Sample ${row.sample} is missing paired FASTQ paths in the validated samplesheet")
            }
            def meta = [
                id: row.sample,
                sample: row.sample,
                family_id: row.family_id,
                sex: row.sex,
                status: row.status,
                assay: row.assay,
                mother_id: row.mother_id,
                father_id: row.father_id,
                single_end: false,
            ]
            return [meta, [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]]
        }

    emit:
    reads       = ch_reads
    samplesheet = VALIDATE_SAMPLESHEET.out.samplesheet
    ped         = VALIDATE_SAMPLESHEET.out.ped
    summary     = VALIDATE_SAMPLESHEET.out.summary
}

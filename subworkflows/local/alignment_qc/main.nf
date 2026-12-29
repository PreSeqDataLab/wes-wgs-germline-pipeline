//
// FASTQ QC -> adapter/quality trimming -> BWA-MEM -> MarkDuplicates ->
// coverage QC (mosdepth + Picard HsMetrics for WES).
//

include { FASTQC }                from '../../../modules/nf-core/fastqc/main'
include { FASTP }                 from '../../../modules/nf-core/fastp/main'
include { BWA_MEM }               from '../../../modules/nf-core/bwa/mem/main'
include { BWAMEM2_MEM }           from '../../../modules/nf-core/bwamem2/mem/main'
include { GATK4_MARKDUPLICATES }  from '../../../modules/nf-core/gatk4/markduplicates/main'
include { GATK4_BASERECALIBRATOR } from '../../../modules/nf-core/gatk4/baserecalibrator/main'
include { GATK4_APPLYBQSR }       from '../../../modules/nf-core/gatk4/applybqsr/main'
include { MOSDEPTH }              from '../../../modules/nf-core/mosdepth/main'
include { PICARD_COLLECTHSMETRICS } from '../../../modules/nf-core/picard/collecthsmetrics/main'
include { COVERAGE_QC }           from '../../../modules/local/coverage_qc/main'

workflow ALIGNMENT_QC {
    take:
    reads             // channel: [ meta, [ fastq_1, fastq_2 ] ]
    fasta_tuple       // channel: [ meta_ref, path(fasta) ]
    fai_tuple         // channel: [ meta_ref, path(fai) ]
    dict_tuple        // channel: [ meta_ref, path(dict) ]
    bwa_index_tuple   // channel: [ meta_index, [ index files ] ]
    target_bed_tuple  // channel: [ meta_target, path(bed) ] or [ [:], [] ]
    bait_bed_tuple    // channel: [ meta_bait, path(bed) ] or [ [:], [] ]
    bqsr_sites_tuple  // channel: [ meta_sites, path(vcf) or [vcf...] ] or [ [:], [] ]
    bqsr_sites_tbi_tuple // channel: [ meta_sites, path(tbi) or [tbi...] ] or [ [:], [] ]

    main:
    def assay = params.assay

    ch_fasta_plain = fasta_tuple.map { _meta, fasta -> fasta }
    ch_fai_plain   = fai_tuple.map { _meta, fai -> fai }
    // Wrap each optional BED in a single-element tuple so `combine` always
    // appends exactly one element, even when the BED path is empty (`[]`).
    ch_target_bed_value = target_bed_tuple.map { _meta, bed -> [ bed ] }
    ch_bait_bed_value   = bait_bed_tuple.map { _meta, bed -> [ bed ] }

    // QC raw reads and trim/quality-filter paired-end reads.
    FASTQC(reads)
    FASTP(reads.map { meta, fastq -> [ meta, fastq, [] ] }, false, false, false)

    // Alignment and duplicate marking.
    def aligner = params.aligner ?: 'bwa-mem'
    if (aligner == 'bwa-mem2') {
        BWAMEM2_MEM(FASTP.out.reads, bwa_index_tuple, fasta_tuple, true)
        ch_aligned_bam = BWAMEM2_MEM.out.bam
    } else {
        BWA_MEM(FASTP.out.reads, bwa_index_tuple, fasta_tuple, true)
        ch_aligned_bam = BWA_MEM.out.bam
    }
    GATK4_MARKDUPLICATES(ch_aligned_bam, ch_fasta_plain, ch_fai_plain)

    ch_marked_bam_bai = GATK4_MARKDUPLICATES.out.bam
        .join(GATK4_MARKDUPLICATES.out.bai, failOnDuplicate: true, failOnMismatch: true)

    // Optional GATK4 Base Quality Score Recalibration (BQSR).
    if (params.run_bqsr) {
        if (assay == 'wes') {
            ch_bqsr_in = ch_marked_bam_bai
                .combine(ch_target_bed_value)
                .map { meta, bam, bai, interval -> [ meta, bam, bai, interval ] }
        } else {
            ch_bqsr_in = ch_marked_bam_bai
                .map { meta, bam, bai -> [ meta, bam, bai, [] ] }
        }
        GATK4_BASERECALIBRATOR(ch_bqsr_in, fasta_tuple, fai_tuple, dict_tuple, bqsr_sites_tuple, bqsr_sites_tbi_tuple)

        // `.first()` keeps this singleton channel a value channel so that the
        // process pairs it with every sample instead of zipping only one task.
        ch_ref3 = fasta_tuple
            .combine(fai_tuple)
            .combine(dict_tuple)
            .map { _m1, fasta, _m2, fai, _m3, dict -> [ [ id: 'reference' ], fasta, fai, dict ] }
            .first()
        // Pair each sample's BAM with its own recalibration table; using
        // `combine` here would create an N x N cartesian product for cohorts.
        ch_bam_table = ch_marked_bam_bai
            .join(GATK4_BASERECALIBRATOR.out.table, failOnDuplicate: true, failOnMismatch: true)
        if (assay == 'wes') {
            ch_apply_in = ch_bam_table
                .combine(ch_target_bed_value)
                .map { meta, bam, bai, table, interval -> [ meta, bam, bai, table, interval ] }
        } else {
            ch_apply_in = ch_bam_table
                .map { meta, bam, bai, table -> [ meta, bam, bai, table, [] ] }
        }
        GATK4_APPLYBQSR(ch_apply_in, ch_ref3, ['bam', 'bai'])
        ch_final_bam_bai = GATK4_APPLYBQSR.out.reads
            .join(GATK4_APPLYBQSR.out.index, failOnDuplicate: true, failOnMismatch: true)
    } else {
        ch_final_bam_bai = ch_marked_bam_bai
    }

    // Coverage: target-aware for WES, windowed for WGS.
    ch_mosdepth_in = ch_final_bam_bai
        .combine(ch_target_bed_value)
        .map { meta, bam, bai, bed -> [ meta, bam, bai, bed ] }

    MOSDEPTH(ch_mosdepth_in, fasta_tuple, [])

    ch_hsmetrics_metrics = channel.empty()
    if (assay == 'wes') {
        ch_hsmetrics_in = ch_final_bam_bai
            .combine(ch_bait_bed_value)
            .combine(ch_target_bed_value)
            .map { meta, bam, bai, bait, target -> [ meta, bam, bai, bait, target ] }

        // ref_gzi is optional and unused by CollectHsMetrics; pass an empty path.
        ch_no_gzi = channel.value([ [:], [] ])

        PICARD_COLLECTHSMETRICS(ch_hsmetrics_in, fasta_tuple, fai_tuple, dict_tuple, ch_no_gzi)
        ch_hsmetrics_metrics = PICARD_COLLECTHSMETRICS.out.metrics

        ch_qc_components = channel.empty()
            .mix(MOSDEPTH.out.summary_txt)
            .mix(MOSDEPTH.out.global_txt)
            .mix(PICARD_COLLECTHSMETRICS.out.metrics)
            .mix(MOSDEPTH.out.regions_bed)
            .map { meta, file_path -> [ meta, file_path ] }
            .groupTuple(by: 0)
    } else {
        ch_qc_components = channel.empty()
            .mix(MOSDEPTH.out.summary_txt)
            .mix(MOSDEPTH.out.global_txt)
            .map { meta, file_path -> [ meta, file_path ] }
            .groupTuple(by: 0)
    }

    ch_coverage_qc_in = ch_qc_components
        .combine(ch_target_bed_value)
        .map { meta, files, bed ->
            def summary = files.find { file_path -> file_path.name.endsWith('.summary.txt') }
            def global  = files.find { file_path -> file_path.name.endsWith('.global.dist.txt') }
            def hs      = files.find { file_path -> file_path.name.endsWith('.coverage_metrics') }
            def regions = files.find { file_path -> file_path.name.endsWith('.regions.bed.gz') }
            if (!summary) {
                error("Coverage QC: could not find a mosdepth summary for sample ${meta.id}")
            }
            return [ meta, summary, global ?: [], regions ?: [], hs ?: [], bed ?: [] ]
        }

    COVERAGE_QC(ch_coverage_qc_in, assay)

    emit:
    bam_bai            = ch_final_bam_bai
    fastqc_zip         = FASTQC.out.zip
    fastp_json         = FASTP.out.json
    fastp_html         = FASTP.out.html
    markdup_metrics    = GATK4_MARKDUPLICATES.out.metrics
    mosdepth_summary   = MOSDEPTH.out.summary_txt
    mosdepth_global_txt = MOSDEPTH.out.global_txt
    hsmetrics_metrics  = ch_hsmetrics_metrics
    coverage_qc        = COVERAGE_QC.out.json
    coverage_qc_files  = COVERAGE_QC.out.all_json.collect()
}

//
// Clinical interpretation layer: family-aware variant filtering, transparent
// ACMG/AMP-style prioritisation and HTML/Markdown report generation.
//

include { FAMILY_INHERITANCE_FILTER } from '../../../modules/local/family_inheritance_filter/main'
include { ACMG_CLASSIFY }             from '../../../modules/local/acmg_classify/main'
include { VARIANT_QC }                from '../../../modules/local/variant_qc/main'
include { CLINICAL_REPORT }           from '../../../modules/local/clinical_report/main'

workflow CLINICAL_INTERPRETATION {
    take:
    vcf_tuple      // channel: [ meta, vcf, tbi ]
    ped            // channel: single path or []
    panel          // channel: single path or []
    constraint     // channel: single path or []
    samplesheet    // channel: single path or []
    coverage_files // channel: single value containing a list of paths (or [])

    main:
    ch_vcf = vcf_tuple.map { meta, vcf, _tbi -> [ meta, vcf ] }

    VARIANT_QC(ch_vcf)
    FAMILY_INHERITANCE_FILTER(ch_vcf, ped, panel)
    ACMG_CLASSIFY(FAMILY_INHERITANCE_FILTER.out.candidates, constraint)

    def report_extra = params.report_extra_args ?: ''
    if (params.report_demo) {
        report_extra = (report_extra + ' --demo').trim()
    }
    if (params.report_generated_at) {
        def generated_at = params.report_generated_at.toString().replace("'", "'\\''")
        report_extra = (report_extra + " --generated-at '${generated_at}'").trim()
    }

    ch_filter_summary = FAMILY_INHERITANCE_FILTER.out.summary.map { _meta, summary -> summary }
    ch_acmg_summary = ACMG_CLASSIFY.out.summary.map { _meta, summary -> summary }

    CLINICAL_REPORT(
        ACMG_CLASSIFY.out.variants,
        samplesheet,
        ped,
        ch_filter_summary,
        ch_acmg_summary,
        coverage_files,
        params.assay ?: '',
        params.report_title ?: 'Germline WES/WGS Clinical Report',
        report_extra
    )

    emit:
    candidates = FAMILY_INHERITANCE_FILTER.out.candidates
    filter_summary = FAMILY_INHERITANCE_FILTER.out.summary
    acmg_variants = ACMG_CLASSIFY.out.variants
    acmg_summary = ACMG_CLASSIFY.out.summary
    variant_qc = VARIANT_QC.out.json
    variant_qc_md = VARIANT_QC.out.markdown
    report_html = CLINICAL_REPORT.out.html
    report_md = CLINICAL_REPORT.out.markdown
    report_data = CLINICAL_REPORT.out.data
}

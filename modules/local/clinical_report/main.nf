process CLINICAL_REPORT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    tuple val(meta), path(acmg_tsv)
    path samplesheet
    path ped
    path filter_summary
    path acmg_summary
    path coverage_files
    val assay
    val title
    val extra_args

    output:
    path 'clinical.report.html',      emit: html
    path 'clinical.report.md',        emit: markdown
    path 'clinical.report_data.json', emit: data
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def safe_title      = title ? title.toString().replace("'", "'\\''") : ''
    def samplesheet_arg = samplesheet    ? "--samplesheet '${samplesheet}'"               : ''
    def ped_arg         = ped            ? "--ped '${ped}'"                               : ''
    def filter_arg      = filter_summary ? "--filter-summary '${filter_summary}'"         : ''
    def acmg_arg        = acmg_summary   ? "--acmg-summary '${acmg_summary}'"             : ''
    def assay_arg       = assay          ? "--assay '${assay}'"                           : ''
    def title_arg       = safe_title     ? "--title '${safe_title}'"                       : ''
    def cov_args        = ''
    if (coverage_files) {
        if (coverage_files instanceof List) {
            cov_args = coverage_files.collect { coverage -> "--coverage-json ${coverage}" }.join(' ')
        } else {
            cov_args = "--coverage-json ${coverage_files}"
        }
    }
    """
    clinical_report.py \\
        --acmg-tsv ${acmg_tsv} \\
        --outdir . \\
        --prefix clinical \\
        ${samplesheet_arg} \\
        ${ped_arg} \\
        ${filter_arg} \\
        ${acmg_arg} \\
        ${assay_arg} \\
        ${title_arg} \\
        ${cov_args} \\
        ${extra_args}
    """

    stub:
    """
    touch clinical.report.html clinical.report.md clinical.report_data.json
    """
}

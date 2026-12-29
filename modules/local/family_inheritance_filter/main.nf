process FAMILY_INHERITANCE_FILTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    tuple val(meta), path(vcf)
    path ped
    path panel

    output:
    tuple val(meta), path('*.clinical_candidates.tsv'), emit: candidates
    tuple val(meta), path('*.filter_summary.json'),     emit: summary
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def ped_arg   = ped        ? "--ped ${ped}"       : ''
    def panel_arg = panel      ? "--panel ${panel}"   : ''
    def extra     = task.ext.args ?: ''
    """
    family_inheritance_filter.py \\
        --vcf ${vcf} \\
        --outdir . \\
        --prefix clinical \\
        ${ped_arg} \\
        ${panel_arg} \\
        ${extra}
    """

    stub:
    """
    touch clinical.clinical_candidates.tsv clinical.filter_summary.json
    """
}

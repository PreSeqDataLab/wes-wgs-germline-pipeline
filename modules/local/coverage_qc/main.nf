process COVERAGE_QC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    tuple val(meta), path(mosdepth_summary), path(global_dist), path(regions_bed), path(hsmetrics), path(target_bed)
    val assay

    output:
    tuple val(meta), path('*.coverage_qc.json'), emit: json
    path('*.coverage_qc.json'),                 emit: all_json
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def global_arg   = global_dist   ? "--global-dist ${global_dist}"     : ''
    def regions_arg  = regions_bed   ? "--regions ${regions_bed}"         : ''
    def hs_arg       = hsmetrics     ? "--hsmetrics ${hsmetrics}"         : ''
    def target_arg   = target_bed    ? "--target-bed ${target_bed}"       : ''
    def extra        = task.ext.args ?: ''
    """
    coverage_qc.py \\
        --sample ${meta.id} \\
        --assay ${assay} \\
        --mosdepth-summary ${mosdepth_summary} \\
        ${global_arg} \\
        ${regions_arg} \\
        ${hs_arg} \\
        ${target_arg} \\
        --outdir . \\
        ${extra}
    """

    stub:
    """
    touch ${meta.id}.coverage_qc.json
    """
}

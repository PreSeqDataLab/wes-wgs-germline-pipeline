process ACMG_CLASSIFY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    tuple val(meta), path(variants)
    path constraint

    output:
    tuple val(meta), path('*.acmg_variants.tsv'), emit: variants
    tuple val(meta), path('*.acmg_summary.json'), emit: summary
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def constraint_arg = constraint ? "--constraint ${constraint}" : ''
    def extra          = task.ext.args ?: ''
    """
    acmg_classify.py \\
        --variants ${variants} \\
        --outdir . \\
        --prefix clinical \\
        ${constraint_arg} \\
        ${extra}
    """

    stub:
    """
    touch clinical.acmg_variants.tsv clinical.acmg_summary.json
    """
}

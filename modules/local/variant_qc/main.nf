process VARIANT_QC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path('*.variant_qc.json'), emit: json
    tuple val(meta), path('*.variant_qc.md'), emit: markdown
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def extra = task.ext.args ?: ''
    """
    variant_qc.py \\
        --vcf ${vcf} \\
        --prefix ${meta.id} \\
        --outdir . \\
        ${extra}
    """

    stub:
    """
    touch ${meta.id}.variant_qc.json ${meta.id}.variant_qc.md
    """
}

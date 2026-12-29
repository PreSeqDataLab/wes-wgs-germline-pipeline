process VALIDATE_SAMPLESHEET {
    tag 'samplesheet'
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    path samplesheet
    val assay
    path target_bed

    output:
    path 'validated_samplesheet.csv', emit: samplesheet
    path 'family.ped',              emit: ped
    path 'validation_summary.json', emit: summary
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    def assay_arg  = assay ? "--assay ${assay}" : ''
    def target_arg = target_bed ? "--target-bed ${target_bed}" : ''
    """
    validate_samplesheet.py \\
        --input ${samplesheet} \\
        --outdir . \\
        ${assay_arg} \\
        ${target_arg} \\
        --check-files
    """

    stub:
    """
    touch validated_samplesheet.csv family.ped validation_summary.json
    """
}

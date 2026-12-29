process GENOME_BED {
    tag 'genome'
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'python:3.12.12-bookworm'

    input:
    path fai

    output:
    path 'genome.bed', emit: bed
    tuple val("${task.process}"), val('python'), eval('python --version | sed "s/Python //"'), topic: versions, emit: versions_python

    script:
    """
    genome_bed.py --fai ${fai} --out genome.bed
    """

    stub:
    """
    touch genome.bed
    """
}

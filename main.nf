#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    wes-wgs-germline-pipeline
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Clinical-oriented germline WES/WGS pipeline built on selected
    nf-core/sarek 3.12.0 and nf-core/raredisease 4.0.0 modules.

    Predict run:
        nextflow run . --step predict --input samplesheet.csv --assay wes \
            --fasta GRCh38.fa --fai GRCh38.fa.fai --dict GRCh38.dict \
            --bwa_index /path/to/bwa_index_dir --target_bed targets.bed \
            [--bait_bed baits.bed] \
            --vep_cache /path/to/vep_cache --outdir results

    See README.md and source/docs/ for reference preparation and validation details.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { GERMLINE_WES_WGS } from './workflows/germline_wes_wgs'
include { paramsHelp; paramsSummaryLog; validateParameters } from 'plugin/nf-schema'

workflow {
    // --version: print pipeline name/version from the manifest and exit.
    if (params.version) {
        log.info "${workflow.manifest.name} v${workflow.manifest.version}"
        System.exit(0)
    }

    // --help / --help_full: render nf-schema CLI help using the usage command
    // below; an optional string passed to --help is used as extra help text.
    if (params.help || params.help_full) {
        log.info paramsHelp(
            [
                command: "nextflow run ${workflow.manifest.name} --step predict --input samplesheet.csv --assay wes --fasta GRCh38.fa --fai GRCh38.fa.fai --dict GRCh38.dict --outdir results",
                showHidden: params.show_hidden,
                fullHelp: params.help_full,
            ],
            (params.help instanceof String && params.help != 'true') ? params.help : ''
        )
        System.exit(0)
    }

    // Startup banner: use green ANSI text unless --monochrome_logs is set.
    if (!params.monochrome_logs) {
        log.info '\033[0;32mWES/WGS germline pipeline\033[0m'
    } else {
        log.info 'WES/WGS germline pipeline'
    }
    // Log a compact summary of the effective parameters before starting.
    log.info paramsSummaryLog([:], workflow)

    // Validate parameters against nextflow_schema.json (can be disabled with
    // --validate_params false). Keep CLI parameter types as provided.
    if (params.validate_params) {
        validateParameters([cast_cli_params: false])
    }

    // Dispatch to the main workflow; --step currently supports predict only.
    GERMLINE_WES_WGS()
}

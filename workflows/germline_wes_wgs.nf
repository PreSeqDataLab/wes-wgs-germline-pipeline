//
// Germline WES/WGS clinical pipeline workflow.
//
// Single entry mode:
//   --step predict (default) full FASTQ -> alignment -> joint calling ->
//                  annotation -> family filtering -> ACMG-style report
//

include { INPUT_CHECK }             from '../subworkflows/local/input_check/main'
include { ALIGNMENT_QC }            from '../subworkflows/local/alignment_qc/main'
include { GERMLINE_CALLING }        from '../subworkflows/local/germline_calling/main'
include { CLINICAL_INTERPRETATION } from '../subworkflows/local/clinical_interpretation/main'
include { GENOME_BED }              from '../modules/local/genome_bed/main'
include { SV_QC }                   from '../modules/local/sv_qc/main'
include { MULTIQC }                 from '../modules/nf-core/multiqc/main'
include { MANTA_GERMLINE }          from '../modules/nf-core/manta/germline/main'
include { PEDDY }                   from '../modules/nf-core/peddy/main'
include { BWA_INDEX }               from '../modules/nf-core/bwa/index/main'
include { BWAMEM2_INDEX }           from '../modules/nf-core/bwamem2/index/main'
include { softwareVersionsToYAML }  from 'plugin/nf-core-utils'

// Validate parameter combinations for --step predict and return the aligner name.
def validatePredictParams() {
    def step = params.step ?: 'predict'
    if (step != 'predict') {
        error("Unsupported --step '${step}'. Expected 'predict'.")
    }

    if (!params.input) {
        error("--input samplesheet.csv is required for --step predict")
    }
    if (!params.assay) {
        error("--assay wes|wgs is required for --step predict")
    }
    if (params.assay == 'wes' && !params.target_bed) {
        error("--assay wes requires --target_bed for target coverage QC and variant calling intervals")
    }
    if (params.bait_bed && params.assay != 'wes') {
        error("--bait_bed is only supported with --assay wes")
    }
    if (!params.fasta || !params.fai || !params.dict) {
        error("--step predict requires --fasta, --fai and --dict reference files")
    }
    def aligner = params.aligner ?: 'bwa-mem'
    if (!(aligner in ['bwa-mem', 'bwa-mem2'])) {
        error("Unsupported --aligner '${aligner}'. Expected 'bwa-mem' or 'bwa-mem2'.")
    }
    if (aligner == 'bwa-mem') {
        if (!params.bwa_index && !params.build_index) {
            error("--step predict with --aligner bwa-mem requires --bwa_index directory or --build_index")
        }
    } else if (!params.bwa_mem2_index && !params.build_index) {
        error("--step predict with --aligner bwa-mem2 requires --bwa_mem2_index directory or --build_index")
    }

    if (!params.skip_vep && !params.vep_cache && !params.vep_gtf) {
        error("--step predict requires --vep_cache (Ensembl VEP cache) or --vep_gtf/--vep_gtf_tbi (or --skip_vep)")
    }
    if (params.vep_cache && params.vep_gtf) {
        error("--vep_cache and --vep_gtf are mutually exclusive")
    }
    if (params.vep_gtf && !params.vep_gtf_tbi) {
        error("--vep_gtf requires --vep_gtf_tbi")
    }
    if (params.vep_gtf_tbi && !params.vep_gtf) {
        error("--vep_gtf_tbi requires --vep_gtf")
    }

    if (params.dbsnp && !params.dbsnp_tbi) {
        error("--dbsnp requires --dbsnp_tbi")
    }
    if (params.dbsnp_tbi && !params.dbsnp) {
        error("--dbsnp_tbi requires --dbsnp")
    }
    if (params.run_bqsr && !params.dbsnp) {
        error("--run_bqsr requires --dbsnp and --dbsnp_tbi known sites")
    }
    if (params.known_indels && !params.known_indels_tbi) {
        error("--known_indels requires --known_indels_tbi")
    }
    if (params.known_indels_tbi && !params.known_indels) {
        error("--known_indels_tbi requires --known_indels")
    }

    if (params.run_sv && params.assay == 'wes' && (!params.sv_bed || !params.sv_bed_tbi)) {
        error("--run_sv with --assay wes requires --sv_bed (bgzip BED) and --sv_bed_tbi")
    }
    if (params.sv_bed && !params.sv_bed_tbi) {
        error("--sv_bed requires --sv_bed_tbi")
    }
    if (params.sv_bed_tbi && !params.sv_bed) {
        error("--sv_bed_tbi requires --sv_bed")
    }

    return aligner
}

workflow GERMLINE_WES_WGS {
    main:
    //
    // Predict mode: full analysis from FASTQ samplesheet to clinical report.
    //
    def aligner = validatePredictParams()

    // Reference channels (value channels can be consumed by many tasks).
    ch_fai = channel.value(file(params.fai, checkIfExists: true))
    ch_fasta_tuple = channel.value([ [ id: 'reference' ], file(params.fasta, checkIfExists: true) ])
    ch_fai_tuple = channel.value([ [ id: 'reference' ], file(params.fai, checkIfExists: true) ])
    ch_dict_tuple = channel.value([ [ id: 'reference' ], file(params.dict, checkIfExists: true) ])

    // `.first()` turns the single process output into a value channel, so the
    // aligner pairs the reference index with every sample in multi-sample runs.
    if (aligner == 'bwa-mem') {
        if (params.bwa_index) {
            ch_bwa_index_tuple = channel.fromPath("${params.bwa_index}/*", checkIfExists: true)
                .collect()
                .map { files -> [ [ id: 'bwa_index' ], files.sort { file_path -> file_path.name } ] }
        } else {
            BWA_INDEX(ch_fasta_tuple)
            ch_bwa_index_tuple = BWA_INDEX.out.index.first()
        }
    } else {
        if (params.bwa_mem2_index) {
            ch_bwa_index_tuple = channel.fromPath("${params.bwa_mem2_index}/*", checkIfExists: true)
                .collect()
                .map { files -> [ [ id: 'bwa_mem2_index' ], files.sort { file_path -> file_path.name } ] }
        } else {
            BWAMEM2_INDEX(ch_fasta_tuple)
            ch_bwa_index_tuple = BWAMEM2_INDEX.out.index.first()
        }
    }

    ch_dbsnp_tuple = params.dbsnp
        ? channel.value([ [ id: 'dbsnp' ], file(params.dbsnp, checkIfExists: true) ])
        : channel.value([ [:], [] ])
    ch_dbsnp_tbi_tuple = params.dbsnp_tbi
        ? channel.value([ [ id: 'dbsnp' ], file(params.dbsnp_tbi, checkIfExists: true) ])
        : channel.value([ [:], [] ])

    if (params.run_bqsr) {
        def site_files = [ file(params.dbsnp, checkIfExists: true) ]
        def site_tbis = [ file(params.dbsnp_tbi, checkIfExists: true) ]
        if (params.known_indels) {
            site_files << file(params.known_indels, checkIfExists: true)
            site_tbis << file(params.known_indels_tbi, checkIfExists: true)
        }
        ch_bqsr_sites_tuple = channel.value([ [ id: 'known_sites' ], site_files ])
        ch_bqsr_sites_tbi_tuple = channel.value([ [ id: 'known_sites' ], site_tbis ])
    } else {
        ch_bqsr_sites_tuple = channel.value([ [:], [] ])
        ch_bqsr_sites_tbi_tuple = channel.value([ [:], [] ])
    }

    ch_target_bed = params.target_bed
        ? channel.value(file(params.target_bed, checkIfExists: true))
        : channel.value([])
    ch_target_bed_tuple = ch_target_bed.map { bed -> [ [ id: 'targets' ], bed ] }
    ch_bait_bed = params.bait_bed
        ? channel.value(file(params.bait_bed, checkIfExists: true))
        : ch_target_bed
    ch_bait_bed_tuple = ch_bait_bed.map { bed -> [ [ id: 'baits' ], bed ] }

    // Validate input samplesheet and build per-sample channels.
    ch_samplesheet = channel.value(file(params.input, checkIfExists: true))
    INPUT_CHECK(ch_samplesheet, params.assay, ch_target_bed)
    ch_ped = INPUT_CHECK.out.ped
    ch_validated_sheet = INPUT_CHECK.out.samplesheet

    // Calling intervals: explicit --intervals, or WES targets, or whole genome from .fai.
    if (params.intervals) {
        ch_intervals = channel.value(file(params.intervals, checkIfExists: true))
    } else if (params.assay == 'wes') {
        ch_intervals = ch_target_bed
    } else {
        GENOME_BED(ch_fai)
        ch_intervals = GENOME_BED.out.bed
    }

    ALIGNMENT_QC(
        INPUT_CHECK.out.reads,
        ch_fasta_tuple,
        ch_fai_tuple,
        ch_dict_tuple,
        ch_bwa_index_tuple,
        ch_target_bed_tuple,
        ch_bait_bed_tuple,
        ch_bqsr_sites_tuple,
        ch_bqsr_sites_tbi_tuple
    )

    GERMLINE_CALLING(
        ALIGNMENT_QC.out.bam_bai,
        ch_fasta_tuple,
        ch_fai_tuple,
        ch_dict_tuple,
        ch_dbsnp_tuple,
        ch_dbsnp_tbi_tuple,
        ch_intervals
    )

    // Optional SV calling (Manta diploid germline). For WES, --sv_bed must
    // be a bgzip-compressed target BED with --sv_bed_tbi.
    if (params.run_sv) {
        def sv_bed = params.sv_bed ? file(params.sv_bed, checkIfExists: true) : []
        def sv_bed_tbi = params.sv_bed_tbi ? file(params.sv_bed_tbi, checkIfExists: true) : []
        ch_manta_in = ALIGNMENT_QC.out.bam_bai.map { meta, bam, bai -> [ meta, bam, bai, sv_bed, sv_bed_tbi ] }
        MANTA_GERMLINE(ch_manta_in, ch_fasta_tuple, ch_fai_tuple, channel.value([]))
        SV_QC(MANTA_GERMLINE.out.diploid_sv_vcf)
    }

    // Optional sample identity / relatedness / sex check with Peddy.
    if (params.run_peddy) {
        ch_peddy_vcf = GERMLINE_CALLING.out.normalized.map { _meta, vcf, tbi -> [ [ id: 'peddy', family: 'all' ], vcf, tbi ] }
        ch_peddy_ped = ch_ped.map { ped -> [ [ id: 'peddy_ped' ], ped ] }
        ch_peddy_sites = params.peddy_sites
            ? channel.value([ [ id: 'peddy_sites' ], file(params.peddy_sites, checkIfExists: true) ])
            : channel.value([ [:], [] ])
        PEDDY(ch_peddy_vcf, ch_peddy_ped, ch_peddy_sites)
    }

    if (!params.skip_clinical) {
        CLINICAL_INTERPRETATION(
            GERMLINE_CALLING.out.annotated,
            ch_ped,
            params.panel ? channel.value(file(params.panel, checkIfExists: true)) : channel.value([]),
            params.gene_constraint ? channel.value(file(params.gene_constraint, checkIfExists: true)) : channel.value([]),
            ch_validated_sheet,
            ALIGNMENT_QC.out.coverage_qc_files
        )
    }

    // Collect software versions from all executed modules.
    ch_versions_yaml = softwareVersionsToYAML(
        softwareVersions: channel.topic('versions'),
        nextflowVersion: workflow.nextflow.version,
    )
    ch_versions_yml = ch_versions_yaml.collectFile(
        storeDir: "${params.outdir}/pipeline_info",
        name: 'software_versions.yml',
        sort: true,
        newLine: true,
    )
    ch_versions_mqc = ch_versions_yaml.collectFile(
        storeDir: "${params.outdir}/pipeline_info",
        name: 'nf_core_wes-wgs-germline-pipeline_software_mqc_versions.yml',
        sort: true,
        newLine: true,
    )

    // Aggregate QC reports into MultiQC.
    ch_multiqc_files = channel.empty()
        .mix(ALIGNMENT_QC.out.fastqc_zip)
        .mix(ALIGNMENT_QC.out.fastp_json)
        .mix(ALIGNMENT_QC.out.fastp_html)
        .mix(ALIGNMENT_QC.out.markdup_metrics)
        .mix(ALIGNMENT_QC.out.mosdepth_summary)
        .mix(ALIGNMENT_QC.out.mosdepth_global_txt)
        .mix(ALIGNMENT_QC.out.hsmetrics_metrics)
        .map { _meta, file_path -> file_path }
        .mix(ch_versions_mqc)
        .collect()

    ch_multiqc_config = file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_in = ch_multiqc_files
        .map { files -> [ [ id: 'multiqc' ], files, ch_multiqc_config, [], [], [] ] }

    MULTIQC(ch_multiqc_in)

    emit:
    software_versions     = ch_versions_yml
    software_versions_mqc = ch_versions_mqc
}

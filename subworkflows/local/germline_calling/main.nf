//
// Germline SNV/indel calling with GATK HaplotypeCaller GVCFs, cohort joint
// genotyping (GenomicsDBImport + GenotypeGVCFs), normalisation and optional
// Ensembl VEP annotation.
//

include { GATK4_HAPLOTYPECALLER }  from '../../../modules/nf-core/gatk4/haplotypecaller/main'
include { GATK4_GENOMICSDBIMPORT } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { GATK4_GENOTYPEGVCFS }    from '../../../modules/nf-core/gatk4/genotypegvcfs/main'
include { BCFTOOLS_NORM }          from '../../../modules/nf-core/bcftools/norm/main'
include { TABIX_TABIX }            from '../../../modules/nf-core/tabix/tabix/main'
include { GATK4_VARIANTFILTRATION } from '../../../modules/nf-core/gatk4/variantfiltration/main'
include { ENSEMBLVEP_VEP }         from '../../../modules/nf-core/ensemblvep/vep/main'

workflow GERMLINE_CALLING {
    take:
    bam_bai         // channel: [ meta, bam, bai ]
    fasta_tuple     // channel: [ meta_ref, path(fasta) ]
    fai_tuple       // channel: [ meta_ref, path(fai) ]
    dict_tuple      // channel: [ meta_ref, path(dict) ]
    dbsnp_tuple     // channel: [ meta_dbsnp, path(dbsnp) ] or [ [:], [] ]
    dbsnp_tbi_tuple // channel: [ meta_dbsnp, path(tbi) ] or [ [:], [] ]
    intervals       // channel: single path (BED / interval_list)

    main:
    // Per-sample GVCF calling.
    ch_hc_in = bam_bai
        .combine(intervals)
        .map { meta, bam, bai, interval -> [ meta, bam, bai, interval, [] ] }

    GATK4_HAPLOTYPECALLER(ch_hc_in, fasta_tuple, fai_tuple, dict_tuple, dbsnp_tuple, dbsnp_tbi_tuple)

    ch_gvcf = GATK4_HAPLOTYPECALLER.out.vcf
        .join(GATK4_HAPLOTYPECALLER.out.tbi, failOnDuplicate: true, failOnMismatch: true)

    // Collect all GVCFs into a single joint-genotyping workspace.
    ch_gendb_in = ch_gvcf
        .map { _meta, vcf, tbi -> [ [ id: 'joint_germline' ], vcf, tbi ] }
        .groupTuple()
        .combine(intervals)
        .map { meta, vcfs, tbis, interval -> [ meta, vcfs, tbis, interval, [], [] ] }

    GATK4_GENOMICSDBIMPORT(ch_gendb_in, false, false, false)

    ch_genotype_in = GATK4_GENOMICSDBIMPORT.out.genomicsdb
        .map { meta, db -> [ meta, db, [], [], [] ] }

    GATK4_GENOTYPEGVCFS(ch_genotype_in, fasta_tuple, fai_tuple, dict_tuple, dbsnp_tuple, dbsnp_tbi_tuple)

    ch_genotyped = GATK4_GENOTYPEGVCFS.out.vcf
        .join(GATK4_GENOTYPEGVCFS.out.tbi, failOnDuplicate: true, failOnMismatch: true)

    // Split multi-allelic records and left-align/check REF against the FASTA.
    BCFTOOLS_NORM(ch_genotyped, fasta_tuple)

    ch_norm_vcf = BCFTOOLS_NORM.out.vcf
    TABIX_TABIX(ch_norm_vcf)

    ch_norm_ready = ch_norm_vcf
        .join(TABIX_TABIX.out.index, failOnDuplicate: true, failOnMismatch: true)

    // GATK4 hard filtering (default); --skip_variant_filter retains raw normalized FILTER values.
    ch_filtered_ready = ch_norm_ready
    if (!params.skip_variant_filter) {
        GATK4_VARIANTFILTRATION(
            ch_norm_ready,
            fasta_tuple,
            fai_tuple,
            dict_tuple,
            channel.value([ [:], [] ])
        )
        ch_filtered_ready = GATK4_VARIANTFILTRATION.out.vcf
            .join(GATK4_VARIANTFILTRATION.out.tbi, failOnDuplicate: true, failOnMismatch: true)
    }

    ch_annotated = ch_filtered_ready
    if (!params.skip_vep && (params.vep_cache || params.vep_gtf)) {
        if (params.vep_gtf && !params.vep_gtf_tbi) {
            error("--vep_gtf requires --vep_gtf_tbi")
        }

        ch_cache = params.vep_cache
            ? channel.value([ [ id: 'vep_cache' ], file(params.vep_cache, checkIfExists: true) ])
            : channel.value([ [:], [] ])
        ch_gtf = params.vep_gtf
            ? channel.value([ file(params.vep_gtf, checkIfExists: true), file(params.vep_gtf_tbi, checkIfExists: true) ])
            : channel.value([ [], [] ])
        ch_vep_extra = channel.value([])

        ch_vep_in = ch_filtered_ready.map { meta, vcf, _tbi -> [ meta, vcf, [] ] }

        ENSEMBLVEP_VEP(
            ch_vep_in,
            params.genome ?: 'GRCh38',
            'homo_sapiens',
            params.vep_cache_version ?: 116,
            ch_cache,
            fasta_tuple,
            ch_vep_extra,
            ch_gtf
        )

        ch_annotated = ENSEMBLVEP_VEP.out.vcf
            .join(ENSEMBLVEP_VEP.out.tbi, failOnDuplicate: true, failOnMismatch: true)
    }

    emit:
    normalized = ch_norm_ready      // channel: [ meta, vcf, tbi ]
    filtered   = ch_filtered_ready  // channel: [ meta, vcf, tbi ]
    annotated  = ch_annotated       // channel: [ meta, vcf, tbi ]
    gvcf       = ch_gvcf            // channel: [ meta, vcf, tbi ]
}

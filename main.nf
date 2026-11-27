#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { FASTP } from './modules/fastp'
include { FASTQC as FASTQC_RAW } from './modules/fastqc'
include { FASTQC as FASTQC_TRIMMED } from './modules/fastqc'
include { BWA_MEM } from './modules/bwa_mem'
include { BWAMEM3_MEM } from './modules/bwamem3_mem'
include { SAMTOOLS_SORT as SORT_PRE_UMI } from './modules/samtools_sort'
include { SAMTOOLS_SORT as SORT_UMI2 } from './modules/samtools_sort'
include { SAMTOOLS_SORT as SORT_STRICT } from './modules/samtools_sort'
include { SAMTOOLS_INDEX as INDEX_PRE_UMI } from './modules/samtools_index'
include { SAMTOOLS_INDEX as INDEX_UMI2 } from './modules/samtools_index'
include { SAMTOOLS_INDEX as INDEX_STRICT } from './modules/samtools_index'
include { SAMTOOLS_FLAGSTAT } from './modules/samtools_flagstat'
include { MOSDEPTH as MOSDEPTH_BEFORE } from './modules/mosdepth'
include { MOSDEPTH as MOSDEPTH_AFTER } from './modules/mosdepth'
include { GENCORE as GENCORE_UMI2 } from './modules/gencore'
include { GENCORE as GENCORE_STRICT } from './modules/gencore'
include { SAMTOOLS_FIXMATE } from './modules/samtools_fixmate'
include { FGBIO_COPY_UMI } from './modules/fgbio_copy_umi'
include { SAMTOOLS_FASTQ as FASTQ_CONSENSUS_FGBIO } from './modules/samtools_fastq'
include { BWA_MEM_INTERLEAVED as BWA_CONSENSUS_FGBIO } from './modules/bwa_mem_interleaved'
include { BWAMEM3_MEM_INTERLEAVED as BWAMEM3_CONSENSUS_FGBIO } from './modules/bwamem3_mem_interleaved'
include { FGBIO_ZIPPER_BAMS as ZIPPER_CONSENSUS_FGBIO } from './modules/fgbio_zipper_bams'
include { FGBIO_GROUP_READS_BY_UMI } from './modules/fgbio_group_reads_by_umi'
include { FGBIO_COLLECT_DUPLEX_METRICS } from './modules/fgbio_collect_duplex_metrics'
include { FGBIO_CALL_DUPLEX_CONSENSUS } from './modules/fgbio_call_duplex_consensus'
include { FGBIO_FILTER_CONSENSUS as FILTER_CONSENSUS_UMI2 } from './modules/fgbio_filter_consensus'
include { FGBIO_FILTER_CONSENSUS as FILTER_CONSENSUS_STRICT } from './modules/fgbio_filter_consensus'
include { FGBIO_ERROR_RATE as FGBIO_ERROR_RATE_UMI2 } from './modules/fgbio_error_rate'
include { FGBIO_ERROR_RATE as FGBIO_ERROR_RATE_STRICT } from './modules/fgbio_error_rate'
include { GATK_MUTECT2 as MUTECT_UMI2 } from './modules/gatk_mutect2'
include { GATK_MUTECT2 as MUTECT_STRICT } from './modules/gatk_mutect2'
include { GATK_LEARN_READ_ORIENTATION as LEARN_ORIENTATION_UMI2 } from './modules/gatk_learn_read_orientation'
include { GATK_LEARN_READ_ORIENTATION as LEARN_ORIENTATION_STRICT } from './modules/gatk_learn_read_orientation'
include { GATK_FILTER_MUTECT_CALLS as FILTER_MUTECT_UMI2 } from './modules/gatk_filter_mutect_calls'
include { GATK_FILTER_MUTECT_CALLS as FILTER_MUTECT_STRICT } from './modules/gatk_filter_mutect_calls'
include { BCFTOOLS_NORM as NORM_MUTECT_UMI2 } from './modules/bcftools_norm'
include { BCFTOOLS_NORM as NORM_MUTECT_STRICT } from './modules/bcftools_norm'
include { BCFTOOLS_NORM as NORM_VARDICT_UMI2 } from './modules/bcftools_norm'
include { BCFTOOLS_NORM as NORM_VARDICT_STRICT } from './modules/bcftools_norm'
include { VARDICT as VARDICT_UMI2 } from './modules/vardict'
include { VARDICT as VARDICT_STRICT } from './modules/vardict'
include { SORT_BY_NAME as SORT_BY_NAME_UMI2 } from './modules/clip_overlaps'
include { SORT_BY_NAME as SORT_BY_NAME_STRICT } from './modules/clip_overlaps'
include { FGBIO_CLIP_OVERLAPS as CLIP_OVERLAPS_UMI2 } from './modules/clip_overlaps'
include { FGBIO_CLIP_OVERLAPS as CLIP_OVERLAPS_STRICT } from './modules/clip_overlaps'
include { PREPARE_LOFREQ_KNOWN_SITES } from './modules/prepare_lofreq_known_sites'
include { LOFREQ_CALL as LOFREQ_UMI2 } from './modules/lofreq_call'
include { LOFREQ_CALL as LOFREQ_STRICT } from './modules/lofreq_call'
include { BCFTOOLS_NORM as NORM_LOFREQ_UMI2 } from './modules/bcftools_norm'
include { BCFTOOLS_NORM as NORM_LOFREQ_STRICT } from './modules/bcftools_norm'
include { PREPARE_CALL_REGIONS } from './modules/prepare_call_regions'
include { MANTA_TUMOR_ONLY as MANTA_UMI2 } from './modules/manta'
include { MANTA_TUMOR_ONLY as MANTA_STRICT } from './modules/manta'
include { CAP_BASE_QUALITY as CAP_QUALITY_UMI2 } from './modules/cap_base_quality'
include { CAP_BASE_QUALITY as CAP_QUALITY_STRICT } from './modules/cap_base_quality'
include { MARK_SV_ARTIFACTS as MARK_SV_ARTIFACTS_UMI2 } from './modules/mark_sv_artifacts'
include { MARK_SV_ARTIFACTS as MARK_SV_ARTIFACTS_STRICT } from './modules/mark_sv_artifacts'
include { BGZIP_TABIX as BGZIP_SV_MARKED } from './modules/bgzip_tabix'
include { MERGE_CALLER_VCFS } from './modules/merge_caller_vcfs'
include { SORT_VCF as SORT_MERGED_UMIS } from './modules/sort_vcf'
include { BGZIP_TABIX as BGZIP_FINAL_MERGE } from './modules/bgzip_tabix'
include { ANNOVAR_CONVERT as CONVERT_FINAL } from './modules/annovar_convert'
include { ANNOVAR_CONVERT as CONVERT_MARKED } from './modules/annovar_convert'
include { ANNOVAR_TABLE as TABLE_FINAL } from './modules/annovar_table'
include { ANNOVAR_TABLE as TABLE_MARKED } from './modules/annovar_table'
include { ADD_DPAF as ADD_DPAF_FINAL } from './modules/add_dpaf'
include { ADD_DPAF as ADD_DPAF_MARKED } from './modules/add_dpaf'
include { STATS_SUMMARY } from './modules/stats_summary'
include { CNVKIT_BATCH } from './modules/cnvkit_batch'
include { CNVKIT_GENEMETRICS } from './modules/cnvkit_genemetrics'
include { CNVKIT_SCATTER } from './modules/cnvkit_scatter'
include { MAKE_VCF_LIST } from './modules/make_vcf_list'
include { MARK_ARTIFACTS } from './modules/mark_artifacts'
include { MULTIQC } from './modules/multiqc'
include { KEEP_IMPORTANT_OUTPUTS } from './modules/keep_important_outputs'
include { TOOL_VERSION } from './modules/tool_version'

workflow {
  if (params.help) {
    log.info helpMessage()
    System.exit(0)
  }

  validate_params()

  ref_bundle_ch = Channel.value(reference_bundle())
  // bwa-mem3 gets only its own index files; bwa gets the reference bundle.
  def bwamem3_index_ch = params.aligner == 'bwa-mem3' ? channel.value(bwamem3_index_bundle()) : channel.empty()
  bed_ch = Channel.value(file(params.bed_file))
  pon_umi2_ch = Channel.value(indexed_vcf_bundle(params.pon_umi2, 'pon_umi2'))
  pon_umi4_ch = Channel.value(indexed_vcf_bundle(params.pon_umi4, 'pon_umi4'))
  germline_ch = Channel.value(indexed_vcf_bundle(params.germline_resource, 'germline_resource'))
  // Inputs of optional stages are only resolved when the stage runs.
  def annovar_dbs_ch = params.skip_annotation ? channel.empty() : channel.value(file(params.annovar_dbs_dir))
  def cnvkit_ref_ch = params.skip_cnvkit ? channel.empty() : channel.value(file(params.cnvkit_reference))
  def merge_script_ch = channel.value(file("${baseDir}/bin/merge_caller_vcfs.py"))
  def mark_sv_script_ch = channel.value(file("${baseDir}/bin/mark_sv_artifacts.py"))
  def fgbio_umi_file_ch = params.consensus == 'fgbio' ? channel.value(file(params.fgbio_umi_file)) : channel.empty()
  multiqc_config_ch = Channel.value(file(multiqc_config_path()))
  multiqc_custom_script_ch = Channel.value(file("${baseDir}/bin/gencore_multiqc_custom.py"))

  // Probe each pinned image once for its tool version. Images are single-sourced
  // from params.containers (conf/containers.config); only the version command lives here.
  def version_commands = [
    fastp        : 'fastp --version',
    fastqc       : 'fastqc --version',
    bwa          : "bwa 2>&1 | grep -i '^Version'; samtools --version | head -n 1",
    bwamem3      : 'bwa-mem3 version 2>&1 | head -n 1',
    samtools     : 'samtools --version',
    mosdepth     : 'mosdepth --version',
    gencore      : 'gencore --version 2>&1',
    fgbio        : 'fgbio --version 2>&1 | grep -o "Version: [0-9.]*"',
    gatk         : 'gatk --version',
    bcftools     : 'bcftools --version',
    vardict      : 'VarDict --version 2>&1 | head -n 5',
    lofreq       : 'lofreq version 2>&1 | head -n 1',
    manta        : 'configManta.py --version 2>&1',
    python_custom: 'python --version 2>&1',
    annovar      : 'table_annovar.pl 2>&1 | grep -i version | head -n 1',
    htslib       : 'bgzip --version 2>&1 | head -n 1',
    cnvkit       : 'cnvkit.py version',
    multiqc      : 'multiqc --version'
  ]

  // Do not pull images of stages that are switched off.
  def skipped_tools = []
  if (params.skip_cnvkit) { skipped_tools << 'cnvkit' }
  if (params.skip_annotation) { skipped_tools << 'annovar' }
  if (params.skip_multiqc) { skipped_tools << 'multiqc' }
  if (params.skip_lofreq) { skipped_tools << 'lofreq' }
  if (params.skip_manta) { skipped_tools << 'manta' }
  if (params.consensus == 'fgbio') { skipped_tools << 'gencore' }
  if (params.consensus != 'fgbio' && !params.clip_overlaps) { skipped_tools << 'fgbio' }
  skipped_tools << (params.aligner == 'bwa-mem3' ? 'bwa' : 'bwamem3')

  version_probe_ch = Channel.fromList(
    version_commands
      .findAll { tool, cmd -> !(tool in skipped_tools) }
      .collect { tool, cmd ->
        tuple(tool, params.containers[tool], cmd)
      }
  )
  TOOL_VERSION(version_probe_ch)
  tool_versions_collected = TOOL_VERSION.out.version.collect()

  read_pairs_ch = Channel
    .fromFilePairs("${params.fastq_dir}/*_R{1,2}*.fastq.gz", flat: true)
    .ifEmpty { error "No paired FASTQ files found under: ${params.fastq_dir}" }

  FASTQC_RAW(
    read_pairs_ch.map { sample_id, r1, r2 ->
      tuple(sample_id, r1, r2, 'raw')
    }
  )
  FASTP(read_pairs_ch)
  FASTQC_TRIMMED(
    FASTP.out.reads.map { sample_id, r1, r2 ->
      tuple(sample_id, r1, r2, 'trimmed')
    }
  )
  // Alignment: bwa mem piped into samtools view (default), or bwa-mem3, which
  // writes the BAM itself. Both write <sample>_001_view.bam.
  def aligned_bam_ch = channel.empty()
  if (params.aligner == 'bwa-mem3') {
    BWAMEM3_MEM(FASTP.out.reads, bwamem3_index_ch)
    aligned_bam_ch = BWAMEM3_MEM.out.bam
  } else {
    BWA_MEM(FASTP.out.reads, ref_bundle_ch)
    aligned_bam_ch = BWA_MEM.out.bam
  }

  SORT_PRE_UMI(
    aligned_bam_ch.map { sample_id, bam ->
      tuple(sample_id, bam, "${sample_id}_002_st_sort.bam")
    }
  )
  INDEX_PRE_UMI(SORT_PRE_UMI.out.bam)
  SAMTOOLS_FLAGSTAT(INDEX_PRE_UMI.out.indexed_bam)

  MOSDEPTH_BEFORE(
    INDEX_PRE_UMI.out.indexed_bam.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, '002_before_gencore')
    },
    bed_ch
  )

  // UMI consensus, two BAMs per sample: umi2 (at least 2 reads per molecule)
  // and strict (duplex only). Both tools start from the fastp-trimmed
  // alignment, where fastp wrote the UMI pair at the end of each read name.
  // gencore reads it from there; fgbio copies it into RX and checks it
  // against the 16 kit UMIs. GroupReadsByUmi needs the mate's mapping quality
  // (MQ). bwa does not write it, so with bwa samtools fixmate adds it first,
  // on bwa's output where the reads are still grouped by name; bwa-mem3
  // writes it itself, so fixmate does not run. GroupReadsByUmi drops
  // secondary and supplementary records, so the -M of the alignment does not
  // matter.
  def consensus_umi2_ch = channel.empty()
  def consensus_strict_ch = channel.empty()
  def consensus_stats_umi2_ch = channel.empty()
  def consensus_stats_strict_ch = channel.empty()
  if (params.consensus == 'fgbio') {
    def umi_input_ch = aligned_bam_ch
    if (params.aligner == 'bwa') {
      SAMTOOLS_FIXMATE(aligned_bam_ch)
      umi_input_ch = SAMTOOLS_FIXMATE.out.bam
    }
    FGBIO_COPY_UMI(umi_input_ch, fgbio_umi_file_ch)
    FGBIO_GROUP_READS_BY_UMI(FGBIO_COPY_UMI.out.bam)
    FGBIO_COLLECT_DUPLEX_METRICS(FGBIO_GROUP_READS_BY_UMI.out.bam)
    FGBIO_CALL_DUPLEX_CONSENSUS(FGBIO_GROUP_READS_BY_UMI.out.bam)
    FASTQ_CONSENSUS_FGBIO(
      FGBIO_CALL_DUPLEX_CONSENSUS.out.bam.map { sample_id, ubam ->
        tuple(sample_id, ubam, 'consensus', "${sample_id}_fgbio_consensus.fastq.gz")
      }
    )
    // The consensus reads are aligned with the same aligner as the raw reads.
    def consensus_aligned_ch = channel.empty()
    if (params.aligner == 'bwa-mem3') {
      BWAMEM3_CONSENSUS_FGBIO(
        FASTQ_CONSENSUS_FGBIO.out.fastq.map { sample_id, fastq, mode ->
          tuple(sample_id, fastq, mode, "${sample_id}_fgbio_consensus.bam")
        },
        bwamem3_index_ch
      )
      consensus_aligned_ch = BWAMEM3_CONSENSUS_FGBIO.out.bam
    } else {
      BWA_CONSENSUS_FGBIO(
        FASTQ_CONSENSUS_FGBIO.out.fastq.map { sample_id, fastq, mode ->
          tuple(sample_id, fastq, mode, "${sample_id}_fgbio_consensus.sam")
        },
        ref_bundle_ch
      )
      consensus_aligned_ch = BWA_CONSENSUS_FGBIO.out.sam
    }
    ZIPPER_CONSENSUS_FGBIO(
      consensus_aligned_ch
        .join(FGBIO_CALL_DUPLEX_CONSENSUS.out.bam)
        .map { sample_id, sam, mode, ubam ->
          tuple(sample_id, sam, ubam, mode, "${sample_id}_fgbio_consensus_mapped.bam")
        },
      ref_bundle_ch
    )
    FILTER_CONSENSUS_UMI2(
      ZIPPER_CONSENSUS_FGBIO.out.bam.map { sample_id, bam ->
        tuple(sample_id, bam, 'umi2', params.fgbio_umi2_filter, "${sample_id}_003_umi_merged.bam")
      },
      ref_bundle_ch
    )
    FILTER_CONSENSUS_STRICT(
      ZIPPER_CONSENSUS_FGBIO.out.bam.map { sample_id, bam ->
        tuple(sample_id, bam, 'strict', params.fgbio_strict_filter, "${sample_id}_003_umi_merged_strict.bam")
      },
      ref_bundle_ch
    )
    consensus_umi2_ch = FILTER_CONSENSUS_UMI2.out.bam
    consensus_strict_ch = FILTER_CONSENSUS_STRICT.out.bam
    consensus_stats_umi2_ch = FGBIO_COPY_UMI.out.stats
      .mix(FGBIO_GROUP_READS_BY_UMI.out.stats)
      .mix(FGBIO_CALL_DUPLEX_CONSENSUS.out.stats)
    consensus_stats_strict_ch = FGBIO_COLLECT_DUPLEX_METRICS.out.stats
  } else {
    GENCORE_UMI2(
      INDEX_PRE_UMI.out.indexed_bam.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'umi2', "${sample_id}_003_umi_merged.bam", params.umi_thr, '')
      },
      ref_bundle_ch,
      bed_ch
    )
    GENCORE_STRICT(
      INDEX_PRE_UMI.out.indexed_bam.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'strict', "${sample_id}_003_umi_merged_strict.bam", 2, '--score_threshold=9 --ratio_threshold=0.9 --duplex_only')
      },
      ref_bundle_ch,
      bed_ch
    )
    consensus_umi2_ch = GENCORE_UMI2.out.bam
    consensus_strict_ch = GENCORE_STRICT.out.bam
    consensus_stats_umi2_ch = GENCORE_UMI2.out.stats
    consensus_stats_strict_ch = GENCORE_STRICT.out.stats
  }

  SORT_UMI2(
    consensus_umi2_ch.map { sample_id, bam ->
      tuple(sample_id, bam, "${sample_id}_004_umi_merged_st_sort.bam")
    }
  )
  SORT_STRICT(
    consensus_strict_ch.map { sample_id, bam ->
      tuple(sample_id, bam, "${sample_id}_004_umi_merged_strict_st_sort.bam")
    }
  )
  // The indexed consensus BAMs are the final BAMs of each UMI mode. Their read
  // group comes from bwa (-R), and gencore and fgbio keep it.
  INDEX_UMI2(SORT_UMI2.out.bam)
  INDEX_STRICT(SORT_STRICT.out.bam)

  // fgbio QC of the final consensus BAMs: error rate per read position and
  // substitution type, inside the panel and away from the germline
  // resource's sites. The files go to MultiQC with the other fgbio metrics.
  if (params.consensus == 'fgbio') {
    FGBIO_ERROR_RATE_UMI2(
      INDEX_UMI2.out.indexed_bam.map { sample_id, bam, bai -> tuple(sample_id, bam, bai, 'umi2') },
      ref_bundle_ch,
      bed_ch,
      germline_ch
    )
    FGBIO_ERROR_RATE_STRICT(
      INDEX_STRICT.out.indexed_bam.map { sample_id, bam, bai -> tuple(sample_id, bam, bai, 'strict') },
      ref_bundle_ch,
      bed_ch,
      germline_ch
    )
    consensus_stats_umi2_ch = consensus_stats_umi2_ch.mix(FGBIO_ERROR_RATE_UMI2.out.stats)
    consensus_stats_strict_ch = consensus_stats_strict_ch.mix(FGBIO_ERROR_RATE_STRICT.out.stats)
  }

  MOSDEPTH_AFTER(
    INDEX_UMI2.out.indexed_bam.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, '005_after_gencore')
    },
    bed_ch
  )

  // VarDict and LoFreq count both mates of a pair where they overlap, so one
  // molecule shows as two reads. With --clip_overlaps (the default) they get
  // BAMs in which fgbio ClipBam has clipped the overlaps. Mutect2 already
  // counts each pair once, and Manta, CNVkit and the coverage stats keep the
  // unclipped BAMs.
  def vd_lf_umi2_bam_ch = INDEX_UMI2.out.indexed_bam
  def vd_lf_strict_bam_ch = INDEX_STRICT.out.indexed_bam
  if (params.clip_overlaps) {
    SORT_BY_NAME_UMI2(
      INDEX_UMI2.out.indexed_bam.map { sample_id, bam, bai -> tuple(sample_id, bam, bai, 'umi2') }
    )
    SORT_BY_NAME_STRICT(
      INDEX_STRICT.out.indexed_bam.map { sample_id, bam, bai -> tuple(sample_id, bam, bai, 'strict') }
    )
    CLIP_OVERLAPS_UMI2(
      SORT_BY_NAME_UMI2.out.bam.map { sample_id, bam, mode ->
        tuple(sample_id, bam, mode, "${sample_id}_005_clipped.bam")
      },
      ref_bundle_ch
    )
    CLIP_OVERLAPS_STRICT(
      SORT_BY_NAME_STRICT.out.bam.map { sample_id, bam, mode ->
        tuple(sample_id, bam, mode, "${sample_id}_005_strict_clipped.bam")
      },
      ref_bundle_ch
    )
    vd_lf_umi2_bam_ch = CLIP_OVERLAPS_UMI2.out.indexed_bam
    vd_lf_strict_bam_ch = CLIP_OVERLAPS_STRICT.out.indexed_bam
  }

  MUTECT_UMI2(
    INDEX_UMI2.out.indexed_bam.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, 'umi2', "${sample_id}_006_Mutect.vcf.gz", "${sample_id}_006_Mutect_bamout.bam")
    },
    ref_bundle_ch,
    bed_ch,
    pon_umi2_ch,
    germline_ch
  )
  MUTECT_STRICT(
    INDEX_STRICT.out.indexed_bam.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, 'strict', "${sample_id}_006_Mutect_strict.vcf.gz", "${sample_id}_006_Mutect_bamout_strict.bam")
    },
    ref_bundle_ch,
    bed_ch,
    pon_umi4_ch,
    germline_ch
  )

  // Read-orientation priors from Mutect2's F1R2 counts, one model per UMI mode.
  LEARN_ORIENTATION_UMI2(
    MUTECT_UMI2.out.f1r2.map { sample_id, f1r2, mode ->
      tuple(sample_id, f1r2, mode, "${sample_id}_006_read_orientation_model.tar.gz")
    }
  )
  LEARN_ORIENTATION_STRICT(
    MUTECT_STRICT.out.f1r2.map { sample_id, f1r2, mode ->
      tuple(sample_id, f1r2, mode, "${sample_id}_006_read_orientation_model_strict.tar.gz")
    }
  )

  FILTER_MUTECT_UMI2(
    MUTECT_UMI2.out.vcf
      .join(LEARN_ORIENTATION_UMI2.out.model)
      .map { sample_id, vcf, tbi, stats, mode, model, _model_mode ->
        tuple(sample_id, vcf, tbi, stats, model, mode, "${sample_id}_006_filtered.vcf.gz")
      },
    ref_bundle_ch
  )
  FILTER_MUTECT_STRICT(
    MUTECT_STRICT.out.vcf
      .join(LEARN_ORIENTATION_STRICT.out.model)
      .map { sample_id, vcf, tbi, stats, mode, model, _model_mode ->
        tuple(sample_id, vcf, tbi, stats, model, mode, "${sample_id}_006_filtered_strict.vcf.gz")
      },
    ref_bundle_ch
  )

  NORM_MUTECT_UMI2(
    FILTER_MUTECT_UMI2.out.vcf.map { sample_id, vcf, tbi, mode ->
      tuple(sample_id, vcf, mode, "${sample_id}_006_filtered_norm.vcf.gz")
    },
    ref_bundle_ch
  )
  NORM_MUTECT_STRICT(
    FILTER_MUTECT_STRICT.out.vcf.map { sample_id, vcf, tbi, mode ->
      tuple(sample_id, vcf, mode, "${sample_id}_006_filtered_strict_norm.vcf.gz")
    },
    ref_bundle_ch
  )

  VARDICT_UMI2(
    vd_lf_umi2_bam_ch.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, 'umi2', "${sample_id}_VarDict0.01.vcf")
    },
    ref_bundle_ch,
    bed_ch
  )
  VARDICT_STRICT(
    vd_lf_strict_bam_ch.map { sample_id, bam, bai ->
      tuple(sample_id, bam, bai, 'strict', "${sample_id}_VarDict0.01_strict.vcf")
    },
    ref_bundle_ch,
    bed_ch
  )

  NORM_VARDICT_UMI2(
    VARDICT_UMI2.out.vcf.map { sample_id, vcf, mode ->
      tuple(sample_id, vcf, mode, "${sample_id}_norm_VarDict0.01.vcf.gz")
    },
    ref_bundle_ch
  )
  NORM_VARDICT_STRICT(
    VARDICT_STRICT.out.vcf.map { sample_id, vcf, mode ->
      tuple(sample_id, vcf, mode, "${sample_id}_norm_VarDict0.01_strict.vcf.gz")
    },
    ref_bundle_ch
  )

  // Normalised caller VCFs to merge, labelled CALLER:MODE.
  def caller_vcfs_ch = channel.empty()
    .mix(NORM_MUTECT_UMI2.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'Mutect:umi2', vcf) })
    .mix(NORM_VARDICT_UMI2.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'VarDict:umi2', vcf) })
    .mix(NORM_MUTECT_STRICT.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'Mutect:strict', vcf) })
    .mix(NORM_VARDICT_STRICT.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'VarDict:strict', vcf) })

  if (!params.skip_lofreq) {
    // Known variant positions for LoFreq source quality, from the germline resource.
    def lofreq_known_sites_ch = channel.value([])
    if (params.lofreq_source_quality) {
      PREPARE_LOFREQ_KNOWN_SITES(germline_ch, bed_ch)
      // Its inputs are values, so the output is a value both modes can reuse.
      lofreq_known_sites_ch = PREPARE_LOFREQ_KNOWN_SITES.out.vcf
    }
    LOFREQ_UMI2(
      vd_lf_umi2_bam_ch.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'umi2', "${sample_id}_LoFreq.vcf")
      },
      ref_bundle_ch,
      bed_ch,
      lofreq_known_sites_ch
    )
    LOFREQ_STRICT(
      vd_lf_strict_bam_ch.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'strict', "${sample_id}_LoFreq_strict.vcf")
      },
      ref_bundle_ch,
      bed_ch,
      lofreq_known_sites_ch
    )
    NORM_LOFREQ_UMI2(
      LOFREQ_UMI2.out.vcf.map { sample_id, vcf, mode ->
        tuple(sample_id, vcf, mode, "${sample_id}_norm_LoFreq.vcf.gz")
      },
      ref_bundle_ch
    )
    NORM_LOFREQ_STRICT(
      LOFREQ_STRICT.out.vcf.map { sample_id, vcf, mode ->
        tuple(sample_id, vcf, mode, "${sample_id}_norm_LoFreq_strict.vcf.gz")
      },
      ref_bundle_ch
    )
    caller_vcfs_ch = caller_vcfs_ch
      .mix(NORM_LOFREQ_UMI2.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'LoFreq:umi2', vcf) })
      .mix(NORM_LOFREQ_STRICT.out.vcf.map { sample_id, vcf, tbi, mode -> tuple(sample_id, 'LoFreq:strict', vcf) })
  }

  // Manta outputs the cleanup has to wait for.
  def sv_outputs_ch = channel.empty()
  if (!params.skip_manta) {
    PREPARE_CALL_REGIONS(bed_ch)
    // The BED is a value input, so the prepared regions are a reusable value too.
    def call_regions_ch = PREPARE_CALL_REGIONS.out.regions
    // fgbio duplex consensus bases reach Q90, but Manta reads qualities only up
    // to Q70, so in fgbio mode Manta gets a copy with capped qualities.
    def manta_umi2_bam_ch = INDEX_UMI2.out.indexed_bam
    def manta_strict_bam_ch = INDEX_STRICT.out.indexed_bam
    if (params.consensus == 'fgbio') {
      CAP_QUALITY_UMI2(
        INDEX_UMI2.out.indexed_bam.map { sample_id, bam, bai ->
          tuple(sample_id, bam, bai, 'umi2', "${sample_id}_005_q70.bam")
        }
      )
      CAP_QUALITY_STRICT(
        INDEX_STRICT.out.indexed_bam.map { sample_id, bam, bai ->
          tuple(sample_id, bam, bai, 'strict', "${sample_id}_005_strict_q70.bam")
        }
      )
      manta_umi2_bam_ch = CAP_QUALITY_UMI2.out.indexed_bam
      manta_strict_bam_ch = CAP_QUALITY_STRICT.out.indexed_bam
    }
    MANTA_UMI2(
      manta_umi2_bam_ch.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'umi2', "${sample_id}_Manta")
      },
      ref_bundle_ch,
      call_regions_ch
    )
    MANTA_STRICT(
      manta_strict_bam_ch.map { sample_id, bam, bai ->
        tuple(sample_id, bam, bai, 'strict', "${sample_id}_Manta_strict")
      },
      ref_bundle_ch,
      call_regions_ch
    )
    sv_outputs_ch = MANTA_UMI2.out.sv.mix(MANTA_STRICT.out.sv).map { sample_id, vcf, tbi, mode -> vcf }

    // SVs that recur across the batch, one batch per UMI mode, like MARK_ARTIFACTS for small variants.
    if (!params.skip_mark_artifacts) {
      MARK_SV_ARTIFACTS_UMI2(
        MANTA_UMI2.out.sv.map { sample_id, vcf, tbi, mode -> vcf }.collect(),
        'umi2',
        mark_sv_script_ch
      )
      MARK_SV_ARTIFACTS_STRICT(
        MANTA_STRICT.out.sv.map { sample_id, vcf, tbi, mode -> vcf }.collect(),
        'strict',
        mark_sv_script_ch
      )
      BGZIP_SV_MARKED(
        MARK_SV_ARTIFACTS_UMI2.out.vcfs
          .mix(MARK_SV_ARTIFACTS_STRICT.out.vcfs)
          .flatten()
          .map { vcf ->
            def vcf_name = vcf.getName()
            def marked_suffix = ['_Manta_strict_tumorSV_artifacts_marked.vcf', '_Manta_tumorSV_artifacts_marked.vcf']
              .find { suffix -> vcf_name.endsWith(suffix) }
            if (!marked_suffix) {
              error "Unexpected marked SV VCF name: ${vcf_name}"
            }
            tuple(vcf_name.substring(0, vcf_name.length() - marked_suffix.length()), vcf)
          }
      )
      sv_outputs_ch = sv_outputs_ch.mix(BGZIP_SV_MARKED.out.vcf.map { sample_id, vcf_gz, tbi -> vcf_gz })
    }
  }

  // One merge of all callers and both UMI modes. The input order sets which
  // mode fills the core GT:AD:AF:DP:SB values, so umi2 goes first.
  def merge_order = ['Mutect:umi2', 'VarDict:umi2', 'LoFreq:umi2', 'Mutect:strict', 'VarDict:strict', 'LoFreq:strict']
  def n_caller_vcfs = params.skip_lofreq ? 4 : 6
  MERGE_CALLER_VCFS(
    caller_vcfs_ch
      .groupTuple(size: n_caller_vcfs)
      .map { sample_id, labels, vcfs ->
        def pairs = [labels, vcfs].transpose().sort { pair -> merge_order.indexOf(pair[0]) }
        tuple(
          sample_id,
          pairs.collect { pair -> "${pair[0]}:${pair[1].getName()}" },
          pairs.collect { pair -> pair[1] },
          "${sample_id}_umi2_and_strict_merged.vcf"
        )
      },
    merge_script_ch
  )
  SORT_MERGED_UMIS(
    MERGE_CALLER_VCFS.out.vcf.map { sample_id, vcf ->
      tuple(sample_id, vcf, "${sample_id}_umi2_and_strict_merged_sorted.vcf")
    }
  )

  BGZIP_FINAL_MERGE(SORT_MERGED_UMIS.out.vcf)

  // Outputs of optional stages. They stay empty when a stage is switched off.
  def marked_csv_ch = channel.empty()
  def stats_summary_ch = channel.empty()
  def cnvkit_plots_ch = channel.empty()
  def cnvkit_logs_ch = channel.empty()
  def multiqc_report_ch = channel.empty()

  if (!params.skip_annotation) {
    CONVERT_FINAL(
      BGZIP_FINAL_MERGE.out.vcf.map { sample_id, vcf_gz, tbi ->
        tuple(sample_id, vcf_gz, 'final', "${sample_id}_umi2_and_strict_merged_sorted_Convert_2_Annovar.avinput")
      }
    )
    TABLE_FINAL(
      CONVERT_FINAL.out.avinput.map { sample_id, avinput, mode ->
        tuple(sample_id, avinput, mode, "${sample_id}_umi2_and_strict_merged_sorted_Annovar")
      },
      annovar_dbs_ch
    )
    ADD_DPAF_FINAL(TABLE_FINAL.out.csv)

    STATS_SUMMARY(
      ADD_DPAF_FINAL.out.csv
        .join(INDEX_UMI2.out.indexed_bam)
        .join(MOSDEPTH_BEFORE.out.stats)
        .join(SAMTOOLS_FLAGSTAT.out.stats)
        .map { sample_id, csv, mode, bam, bai, mosdepth_files, flagstat_files ->
          tuple(sample_id, csv, bam, bai, mosdepth_files, flagstat_files)
        },
      bed_ch
    )
    stats_summary_ch = STATS_SUMMARY.out.stats
  }

  if (!params.skip_cnvkit) {
    CNVKIT_BATCH(INDEX_UMI2.out.indexed_bam, cnvkit_ref_ch)
    CNVKIT_GENEMETRICS(CNVKIT_BATCH.out.cnvkit_files)
    CNVKIT_SCATTER(CNVKIT_GENEMETRICS.out.cnvkit_files)
    cnvkit_plots_ch = CNVKIT_SCATTER.out.plots
    cnvkit_logs_ch = CNVKIT_SCATTER.out.logs
  }

  if (!params.skip_mark_artifacts) {
    MAKE_VCF_LIST(
      BGZIP_FINAL_MERGE.out.vcf
        .map { sample_id, vcf_gz, tbi -> vcf_gz }
        .ifEmpty { error "No final merged VCFs were produced. Artifact marking requires all samples to complete BGZIP_FINAL_MERGE successfully." }
        .collect()
    )
    MARK_ARTIFACTS(MAKE_VCF_LIST.out.list)

    if (!params.skip_annotation) {
      marked_for_annovar = MARK_ARTIFACTS.out.marked_vcfs
        .flatten()
        .map { vcf_gz ->
          def marked_suffix = '_umi2_and_strict_merged_sorted_artifacts_marked.vcf.gz'
          def vcf_name = vcf_gz.getName()
          if (!vcf_name.endsWith(marked_suffix)) {
            error "Unexpected marked artifact VCF name: ${vcf_name}"
          }
          def sample_id = vcf_name.substring(0, vcf_name.length() - marked_suffix.length())
          tuple(sample_id, vcf_gz, 'marked', "${sample_id}_umi2_and_strict_merged_sorted_artifacts_marked.avinput")
        }

      CONVERT_MARKED(marked_for_annovar)
      TABLE_MARKED(
        CONVERT_MARKED.out.avinput.map { sample_id, avinput, mode ->
          tuple(sample_id, avinput, mode, "${sample_id}_umi2_and_strict_merged_sorted_artifacts_marked_Annovar")
        },
        annovar_dbs_ch
      )
      ADD_DPAF_MARKED(TABLE_MARKED.out.csv)
      marked_csv_ch = ADD_DPAF_MARKED.out.csv
    }
  }

  // The full run waits for the annotated, artifact-marked CSVs. Without those
  // stages, the final merged VCF is the last per-sample output instead.
  def full_chain = !params.skip_annotation && !params.skip_mark_artifacts
  def last_sample_outputs_ch = full_chain
    ? marked_csv_ch.map { sample_id, csv, mode -> tuple(sample_id, csv) }
    : BGZIP_FINAL_MERGE.out.vcf.map { sample_id, vcf_gz, tbi -> tuple(sample_id, vcf_gz) }

  if (!params.skip_multiqc) {
    multiqc_completion_inputs = Channel
      .empty()
      .mix(last_sample_outputs_ch.map { sample_id, last_file -> last_file })
      .mix(cnvkit_logs_ch)
      .flatten()
      .collect()

    MULTIQC(
      FASTQC_RAW.out.reports.map { sample_id, reports, mode -> reports }.flatten().collect(),
      FASTQC_TRIMMED.out.reports.map { sample_id, reports, mode -> reports }.flatten().collect(),
      FASTP.out.stats.flatten().collect(),
      SAMTOOLS_FLAGSTAT.out.stats.map { sample_id, files -> files }.flatten().collect(),
      MOSDEPTH_BEFORE.out.stats.map { sample_id, files -> files }.flatten().collect(),
      MOSDEPTH_AFTER.out.stats.map { sample_id, files -> files }.flatten().collect(),
      consensus_stats_umi2_ch.flatten().collect().ifEmpty([]),
      consensus_stats_strict_ch.flatten().collect().ifEmpty([]),
      multiqc_completion_inputs,
      tool_versions_collected,
      multiqc_config_ch,
      multiqc_custom_script_ch
    )
    multiqc_report_ch = MULTIQC.out.report
  }

  cleanup_completion_inputs = Channel
    .empty()
    .mix(multiqc_report_ch)
    .mix(last_sample_outputs_ch.map { sample_id, last_file -> last_file })
    .mix(stats_summary_ch)
    .mix(cnvkit_plots_ch)
    .mix(cnvkit_logs_ch)
    .mix(sv_outputs_ch)
    .flatten()
    .map { file_obj -> file_obj.toString() }
    .collect()

  KEEP_IMPORTANT_OUTPUTS(
    last_sample_outputs_ch.map { sample_id, last_file -> sample_id }.collect(),
    cleanup_completion_inputs,
    keepImportantEnabled()
  )

  // Per-sample provenance: after the run, reconstruct the exact resolved shell
  // command of every task (from its work dir's .command.sh) and write one log per
  // sample into <outdir>/<sample>/stats/. Runs on the host after KEEP_IMPORTANT_OUTPUTS,
  // which preserves each sample's stats/ dir. Registered from inside the workflow
  // body because the new Nextflow parser forbids bare top-level statements.
  workflow.onComplete {
    try {
      writePerSampleCommandLogs()
    }
    catch (Exception e) {
      println "[commands-log] Skipped per-sample command logs: ${e.message}"
    }
  }
}

def writePerSampleCommandLogs() {
  def traceFile = file("${params.outdir}/pipeline_info/execution_trace.txt")
  if (!traceFile.exists()) {
    println "[commands-log] Trace file not found (${traceFile}); command logs not written."
    return
  }
  if (params.cleanup_work) {
    println "[commands-log] cleanup_work=true removes task work dirs; .command.sh may be gone and logs incomplete."
  }

  def lines = traceFile.readLines()
  if (lines.size() < 2) {
    return
  }

  def header = lines[0].split('\t')
  def nameIdx = header.findIndexOf { it.trim() == 'name' }
  def workdirIdx = header.findIndexOf { it.trim() == 'workdir' }
  if (nameIdx < 0 || workdirIdx < 0) {
    println "[commands-log] Trace lacks 'name'/'workdir' columns; command logs not written."
    return
  }

  def logs = [:].withDefault { [] }   // sample -> ordered list of entry strings
  def missing = 0

  lines.drop(1).each { line ->
    if (!line?.trim()) return
    def cols = line.split('\t')
    if (cols.size() <= Math.max(nameIdx, workdirIdx)) return

    def name = cols[nameIdx].trim()
    def workdir = cols[workdirIdx].trim()
    if (!workdir) return

    def tag = null
    def matcher = (name =~ /\(([^)]*)\)/)
    if (matcher.find()) {
      tag = matcher.group(1).trim()
    }
    def sample = (tag && tag != 'null') ? tag.split(':')[0].trim() : 'cohort'
    if (!sample || sample == 'null') {
      sample = 'cohort'
    }

    def cmdFile = file("${workdir}/.command.sh")
    def body
    if (cmdFile.exists()) {
      body = cmdFile.text.trim()
    }
    else {
      missing = missing + 1
      body = "(.command.sh not found in ${workdir})"
    }

    def bar = '#'.multiply(78)
    def entry = bar + '\n' +
                "# process : ${name}\n" +
                "# tag     : ${tag ?: '-'}\n" +
                "# workdir : ${workdir}\n" +
                bar + '\n' +
                body + '\n\n'
    logs[sample] << entry
  }

  logs.each { sample, entries ->
    def statsDir = file("${params.outdir}/${sample}/stats")
    statsDir.mkdirs()
    def outFile = file("${statsDir}/${sample}_pipeline_commands.log")
    outFile.text = "# Resolved shell commands for sample '${sample}'\n" +
                   "# Run: ${workflow.runName}  |  completed: ${workflow.complete}\n\n" +
                   entries.join('')
    println "[commands-log] Wrote ${outFile}"
  }

  if (missing > 0) {
    println "[commands-log] ${missing} task(s) had no .command.sh (work dir removed?); those entries are placeholders."
  }
}

def helpMessage() {
  return """
  ============================================================
   HemaLab HyperPETE Hematology Pipeline
  ============================================================
  Usage:
    nextflow run main.nf [options] -profile <profile>
    nextflow run main.nf --help        show this message

  Flow:
    fastp -> bwa mem | samtools view (or bwa-mem3) -> UMI consensus, two BAMs
    per sample (umi2: molecules with 2 or more reads; strict: duplex only)
    -> Mutect2, VarDict, LoFreq and Manta on both -> one merged VCF
    -> annotation, artifact marking, CNVkit, MultiQC.
    Final BAMs: <sample>_004_umi_merged_st_sort.bam and
    <sample>_004_umi_merged_strict_st_sort.bam, with indexes.

  Required arguments:
    --fastq_dir            Directory with paired FASTQ files (*_R1/_R2*.fastq.gz)
    --bed_file             Target regions BED file
    --ref_file             Reference FASTA (expects .fai, a .dict and, for bwa, .amb .ann .bwt .pac .sa alongside it)
    --pon_umi2             Panel of Normals VCF for umi2 mode (needs matching .tbi or .idx)
    --pon_umi4             Panel of Normals VCF for strict (UMI4) mode (needs matching .tbi or .idx)
    --germline_resource    Germline resource VCF, e.g. gnomAD (needs matching .tbi or .idx)
    --annovar_dbs_dir      ANNOVAR humandb directory (not needed with --skip_annotation)
    --cnvkit_reference     CNVkit reference .cnn file (not needed with --skip_cnvkit)

  Alignment:
    --aligner              bwa (default) or bwa-mem3 (writes the BAM itself, needs its own index)
    --bwamem3_index        Prefix of the bwa-mem3 index: <prefix>.bwt.2bit.64 .amb .ann .pac
                           (default: --ref_file, so the files sit next to the FASTA)

  UMI consensus:
    --consensus            gencore (default) or fgbio
    gencore route:
    --umi_thr              Reads a molecule needs for a umi2 consensus read (default: 2)
    fgbio route:
    --fgbio_umi_file       Known UMIs, one per line (default: assets/hyperpete_umis.txt)
    --fgbio_consensus_args Options for CallDuplexConsensusReads
                           (default: --min-reads 2 1 0 --min-input-base-quality 20)
    --fgbio_umi2_filter    FilterConsensusReads options for the umi2 BAM (default: --min-reads 2 1 0
                           --min-base-quality 30 --max-base-error-rate 0.2)
    --fgbio_strict_filter  FilterConsensusReads options for the strict BAM (default: --min-reads 2 1 1
                           --min-base-quality 30 --max-base-error-rate 0.1 --require-single-strand-agreement true)

  Variant calling and merge:
    --min_pass_callers     Callers that must report PASS for the merged FILTER=PASS (default: 2)
    --veto_filters         Caller filters that block PASS anyway, comma-separated (default: panel_of_normals)
    --require_umi2_call    PASS also needs a call in umi2 mode; strict-only calls get StrictOnly (default: true)
    --clip_overlaps        Clip overlapping mates for VarDict and LoFreq, so a molecule counts once (default: true)
    --lofreq_source_quality  LoFreq source quality, with known sites from the germline resource (default: true)
    --sv_artifact_threshold  Batch fraction that marks a recurrent Manta SV (default: 0.5)
    --sv_artifact_window     Extra bp allowed between matching SV breakpoints (default: 10)

  Optional stages (all run by default; true skips the stage):
    --skip_lofreq          Do not run LoFreq (the merge then uses Mutect2 and VarDict only)
    --skip_manta           Do not run Manta
    --skip_cnvkit          Do not run CNVkit
    --skip_annotation      Do not run ANNOVAR, add_dpaf or the stats summary
    --skip_mark_artifacts  Do not run cohort artifact marking (small variants and Manta SVs)
    --skip_multiqc         Do not run MultiQC

  Output and run settings:
    --outdir               Output directory (default: results)
    --work_dir             Nextflow work directory (default: <outdir>/work)
    --publish_mode         Nextflow publishDir mode (default: copy)
    --keep_important       After a successful run, keep only the key outputs of each sample (default: false;
                           --keep-important works too)
    --cleanup_work         Delete the work directory after a successful run (default: false)
    --multiqc_config       Custom MultiQC config (default: the bundled multiqc_config.yaml)
    --ref_dict             Sequence dictionary (default: --ref_file with .fa/.fasta replaced by .dict)

  Container images:
    Pinned by digest in conf/containers.config (params.containers).

  Execution profiles (-profile):
    docker | singularity | apptainer | slurm   (combine, e.g. -profile singularity,slurm)
    local_test                                 workstation resource caps, use with docker

  Params file:
    Instead of passing every --option, point at a YAML params file with -params-file.
    assets/default.hpc.params.yml holds this pipeline's default HPC reference paths
    (bed, reference genome, PoN, germline resource, CNVkit reference) — copy it,
    adjust paths for your environment, and override just what differs per run:

    nextflow run main.nf \\
      -profile singularity,slurm \\
      -params-file assets/default.hpc.params.yml \\
      --fastq_dir /data/fastq \\
      --outdir /path/to/results

    assets/params.example.yml is a bare template with no site-specific paths filled in.

  Example (all options on the command line):
    nextflow run main.nf \\
      --fastq_dir /data/fastq \\
      --bed_file /refs/panel.bed \\
      --ref_file /refs/genome.fa \\
      --annovar_dbs_dir /refs/annovar/humandb \\
      --pon_umi2 /refs/pon_umi2.vcf.gz \\
      --pon_umi4 /refs/pon_umi4.vcf.gz \\
      --germline_resource /refs/af-only-gnomad.vcf.gz \\
      --cnvkit_reference /refs/cnvkit_reference.cnn \\
      -profile singularity,slurm
  ============================================================
  """.stripIndent()
}

def validate_params() {
  def requiredPaths = [
    'fastq_dir',
    'bed_file',
    'ref_file',
    'pon_umi2',
    'pon_umi4',
    'germline_resource'
  ]
  if (!params.skip_annotation) {
    requiredPaths << 'annovar_dbs_dir'
  }
  if (!params.skip_cnvkit) {
    requiredPaths << 'cnvkit_reference'
  }

  requiredPaths.each { key ->
    def value = params[key]
    if (!value) {
      error "Missing required parameter: --${key}"
    }
    if (value.toString().contains('/path/to')) {
      error "Parameter --${key} still has a placeholder value: ${value}"
    }
    if (!file(value).exists()) {
      error "Parameter --${key} path does not exist: ${value}"
    }
  }

  if (!(params.aligner in ['bwa', 'bwa-mem3'])) {
    error "--aligner must be bwa or bwa-mem3, not: ${params.aligner}"
  }
  reference_bundle_paths().each { path ->
    if (!file(path).exists()) {
      error "Required reference bundle file does not exist: ${path}"
    }
  }
  if (params.aligner == 'bwa-mem3') {
    bwamem3_index_paths().each { path ->
      if (!file(path).exists()) {
        error "bwa-mem3 index file does not exist: ${path} (bwa-mem3 index <ref_file> builds it)"
      }
    }
  }

  indexed_vcf_bundle_paths(params.pon_umi2, 'pon_umi2')
  indexed_vcf_bundle_paths(params.pon_umi4, 'pon_umi4')
  indexed_vcf_bundle_paths(params.germline_resource, 'germline_resource')
  if (!(params.consensus in ['gencore', 'fgbio'])) {
    error "--consensus must be gencore or fgbio, not: ${params.consensus}"
  }
  if (params.consensus == 'fgbio' && !file(params.fgbio_umi_file).exists()) {
    error "UMI list for fgbio does not exist: ${params.fgbio_umi_file}"
  }

  if (!params.skip_multiqc && !file(multiqc_config_path()).exists()) {
    error "MultiQC config path does not exist: ${multiqc_config_path()}"
  }
}

def keepImportantEnabled() {
  def commandLineValue = keepImportantFromCommandLine()
  if (commandLineValue != null) {
    return commandLineValue
  }

  def value = null
  ['keep-important', 'keep_important', 'keepImportant', 'keepimportant'].find { key ->
    try {
      if (params.containsKey(key)) {
        value = params[key]
        return true
      }
    }
    catch (ignored) {
      // Some Nextflow versions expose params as a scope rather than a plain map.
    }
    return false
  }

  return boolParam(value)
}

def keepImportantFromCommandLine() {
  def cmd = workflow.commandLine?.toString()
  if (!cmd) {
    return null
  }

  def matcher = cmd =~ /(?:^|\s)--keep-important(?:=(\S+)|\s+(\S+))?/
  if (!matcher.find()) {
    return null
  }

  def value = matcher.group(1) ?: matcher.group(2)
  if (value == null || value.startsWith('--')) {
    return true
  }
  return boolParam(value)
}

def boolParam(value) {
  if (value instanceof Boolean) {
    return value
  }
  def normalized = value?.toString()?.trim()?.replaceAll(/^['"]|['"]$/, '')?.toLowerCase()
  return normalized in ['true', '1', 'yes', 'y', 'on']
}

def multiqc_config_path() {
  return params.multiqc_config ?: "${baseDir}/multiqc_config.yaml"
}

def indexed_vcf_bundle(pathValue, label) {
  indexed_vcf_bundle_paths(pathValue, label).collect { file(it) }
}

def indexed_vcf_bundle_paths(pathValue, label) {
  def vcf = pathValue.toString()
  def tbi = "${vcf}.tbi"
  def idx = "${vcf}.idx"

  if (file(tbi).exists()) {
    return [vcf, tbi]
  }
  if (file(idx).exists()) {
    return [vcf, idx]
  }

  error "Required index for --${label} was not found. Expected either ${tbi} or ${idx}"
}

def reference_bundle() {
  reference_bundle_paths().collect { file(it) }
}

def reference_bundle_paths() {
  def ref = params.ref_file.toString()
  def dict = params.ref_dict ?: ref.replaceFirst(/\.(fa|fasta)$/, '.dict')

  // The bwa index is only needed with bwa; bwa-mem3 has its own (below).
  def bwa_index = params.aligner == 'bwa-mem3' ? [] : ["${ref}.amb", "${ref}.ann", "${ref}.bwt", "${ref}.pac", "${ref}.sa"]
  return [ref] + bwa_index + ["${ref}.fai", dict]
}
// bwa-mem3 index: <prefix>.bwt.2bit.64 with .amb, .ann and .pac, which are the
// same files as bwa's for the same FASTA. The prefix defaults to --ref_file.
def bwamem3_index_bundle() {
  bwamem3_index_paths().collect { file(it) }
}
def bwamem3_index_paths() {
  def prefix = (params.bwamem3_index ?: params.ref_file).toString()
  return ["${prefix}.bwt.2bit.64", "${prefix}.amb", "${prefix}.ann", "${prefix}.pac"]
}

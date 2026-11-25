// Filters and masks the aligned duplex consensus reads for one UMI mode. It
// holds the whole reference in memory (about 3 GB for hg38), so it needs a
// heap of 4 GB or more.
// filter_args hold the mode rules (see params.fgbio_umi2_filter and
// params.fgbio_strict_filter). The output goes on to the usual sort and index.
process FGBIO_FILTER_CONSENSUS {
  tag "$sample_id:$mode"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "stout_sterr/*"

  input:
  tuple val(sample_id), path(bam), val(mode), val(filter_args), val(output_bam)
  path ref_files

  output:
  tuple val(sample_id), path("$output_bam"), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  def mem_gb = task.memory ? Math.max(1, (task.memory.toGiga() as int) - 1) : 4
  """
  mkdir -p stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp --compression 1 FilterConsensusReads \
    --input ${bam} \
    --output ${output_bam} \
    --ref ${ref_name} \
    ${filter_args} \
    > stout_sterr/${sample_id}_${mode}_fgbio_filter_consensus.out \
    2> stout_sterr/${sample_id}_${mode}_fgbio_filter_consensus.err
  rm -rf tmp
  """
}

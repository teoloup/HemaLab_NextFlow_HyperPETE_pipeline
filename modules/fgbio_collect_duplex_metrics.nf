// Duplex sequencing QC from the grouped raw reads: family sizes per strand,
// duplex yield at downsampled depths and UMI counts.
process FGBIO_COLLECT_DUPLEX_METRICS {
  tag "$sample_id"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(grouped_bam)

  output:
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def mem_gb = task.memory ? Math.max(1, (task.memory.toGiga() as int) - 1) : 4
  """
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp CollectDuplexSeqMetrics \
    --input ${grouped_bam} \
    --output stats/${sample_id}_fgbio_duplex \
    --duplex-umi-counts \
    > stout_sterr/${sample_id}_fgbio_collect_duplex_metrics.out \
    2> stout_sterr/${sample_id}_fgbio_collect_duplex_metrics.err
  rm -rf tmp
  """
}

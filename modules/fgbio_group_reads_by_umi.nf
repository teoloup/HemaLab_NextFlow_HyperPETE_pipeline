// Groups read pairs from the same source molecule by mapping positions and
// the duplex UMI pair (paired strategy: A-B on one strand matches B-A on the
// other). The input is sorted internally into template-coordinate order.
process FGBIO_GROUP_READS_BY_UMI {
  tag "$sample_id"
  label 'fgbio'
  label 'high_mem'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "{stats,stout_sterr}/*"

  input:
  tuple val(sample_id), path(bam)

  output:
  tuple val(sample_id), path("${sample_id}_fgbio_grouped.bam"), emit: bam
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def mem_gb = task.memory ? Math.max(2, (task.memory.toGiga() as int) - 1) : 8
  """
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp --compression 1 --async-io GroupReadsByUmi \
    --input ${bam} \
    --output ${sample_id}_fgbio_grouped.bam \
    --strategy Paired \
    --edits 1 \
    --family-size-histogram stats/${sample_id}_fgbio_family_sizes.txt \
    --grouping-metrics stats/${sample_id}_fgbio_grouping_metrics.txt \
    > stout_sterr/${sample_id}_fgbio_group_reads_by_umi.out \
    2> stout_sterr/${sample_id}_fgbio_group_reads_by_umi.err
  rm -rf tmp
  """
}

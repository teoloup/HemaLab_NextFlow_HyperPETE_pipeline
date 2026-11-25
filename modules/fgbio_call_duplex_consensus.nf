// Duplex consensus reads from grouped raw reads. Single-strand molecules are
// kept here (the last --min-reads value can be 0), so one consensus BAM serves
// both UMI modes; FGBIO_FILTER_CONSENSUS then applies the per-mode rules.
// The output is unmapped and is aligned again afterwards.
process FGBIO_CALL_DUPLEX_CONSENSUS {
  tag "$sample_id"
  label 'fgbio'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "{stats,stout_sterr}/*"

  input:
  tuple val(sample_id), path(grouped_bam)

  output:
  tuple val(sample_id), path("${sample_id}_fgbio_consensus_unmapped.bam"), emit: bam
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def mem_gb = task.memory ? Math.max(2, (task.memory.toGiga() as int) - 1) : 8
  """
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp --compression 1 CallDuplexConsensusReads \
    --input ${grouped_bam} \
    --output ${sample_id}_fgbio_consensus_unmapped.bam \
    ${params.fgbio_consensus_args} \
    --threads ${task.cpus} \
    --stats stats/${sample_id}_fgbio_consensus_stats.txt \
    > stout_sterr/${sample_id}_fgbio_call_duplex_consensus.out \
    2> stout_sterr/${sample_id}_fgbio_call_duplex_consensus.err
  rm -rf tmp
  """
}

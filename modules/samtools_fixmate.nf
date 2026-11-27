// Prepares bwa's alignment for fgbio (only used with --consensus fgbio and
// --aligner bwa; bwa-mem3 writes MQ itself):
// samtools fixmate adds the mate's mapping quality (MQ) and CIGAR (MC).
// fgbio GroupReadsByUmi needs MQ on every paired read, and bwa does not write
// it. fixmate needs the reads grouped by name, as bwa writes them, so it runs
// on the alignment before the coordinate sort. The read group comes from bwa
// (-R); CallDuplexConsensusReads copies its sample (SM) and library (LB) into
// the read group of the consensus reads.
process SAMTOOLS_FIXMATE {
  tag "$sample_id"
  label 'samtools'
  label 'medium'

  input:
  tuple val(sample_id), path(bam)

  output:
  tuple val(sample_id), path("${sample_id}_fixmate.bam"), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  """
  mkdir -p stout_sterr
  samtools fixmate -@ ${task.cpus} ${bam} ${sample_id}_fixmate.bam \\
    > stout_sterr/${sample_id}_samtools_fixmate.out \\
    2> stout_sterr/${sample_id}_samtools_fixmate.err
  """
}

// Prepares bwa's alignment for fgbio (only used with --consensus fgbio):
// - samtools fixmate adds the mate's mapping quality (MQ) and CIGAR (MC).
//   fgbio GroupReadsByUmi needs MQ on every paired read, and bwa does not write
//   it. fixmate needs the reads grouped by name, as bwa writes them, so it runs
//   on the alignment before the coordinate sort.
// - samtools addreplacerg gives every read a read group with the sample (SM)
//   and library (LB). CallDuplexConsensusReads copies them into the read group
//   of the consensus reads; GATK AddOrReplaceReadGroups later rejects a read
//   group without SM.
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
  set -o pipefail
  mkdir -p stout_sterr
  samtools fixmate -@ ${task.cpus} ${bam} - \\
    2> stout_sterr/${sample_id}_samtools_fixmate.err \\
    | samtools addreplacerg -r ID:A -r SM:${sample_id} -r LB:${sample_id} \\
    -o ${sample_id}_fixmate.bam - \\
    > stout_sterr/${sample_id}_samtools_addreplacerg.out \\
    2> stout_sterr/${sample_id}_samtools_addreplacerg.err
  """
}

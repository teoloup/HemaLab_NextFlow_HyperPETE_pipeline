// Unmapped BAM to one interleaved FASTQ (R1 and R2 alternating, /1 and /2
// appended), the input of bwa mem -p. samtools 1.9 streams it to stdout.
process SAMTOOLS_FASTQ {
  tag "$sample_id:$mode"
  label 'samtools'
  label 'medium'

  input:
  tuple val(sample_id), path(bam), val(mode), val(output_fastq)

  output:
  tuple val(sample_id), path("$output_fastq"), val(mode), emit: fastq
  path "stout_sterr/*", emit: logs

  script:
  """
  set -o pipefail
  mkdir -p stout_sterr
  samtools fastq -@ ${task.cpus} ${bam} \
    2> stout_sterr/${sample_id}_${mode}_samtools_fastq.err \
    | gzip -1 > ${output_fastq}
  touch stout_sterr/${sample_id}_${mode}_samtools_fastq.out
  """
}

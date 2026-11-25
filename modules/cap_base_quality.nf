// Caps base qualities at Q70 for Manta, which reads qualities only up to 70.
// fgbio duplex consensus bases reach Q90 (the two strand qualities added up).
// Only Manta gets the capped copy; the small-variant callers keep fgbio's values.
process CAP_BASE_QUALITY {
  tag "$sample_id:$mode"
  label 'samtools'
  label 'medium'

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode), val(output_bam)

  output:
  tuple val(sample_id), path("$output_bam"), path("${output_bam}.bai"), emit: indexed_bam
  path "stout_sterr/*", emit: logs

  script:
  """
  mkdir -p stout_sterr
  # Q70 is the character 'g' (70 + 33): every quality character above it becomes 'g'.
  samtools view -h -@ ${task.cpus} ${bam} \\
    | perl -pe 'unless (/^@/) { my @f = split(/\\t/, \$_, 12); \$f[10] =~ tr/h-~/g/; \$_ = join("\\t", @f) }' \\
    | samtools view -b -@ ${task.cpus} -o ${output_bam} - \\
    2> stout_sterr/${sample_id}_${mode}_cap_base_quality.err
  samtools index ${output_bam}
  touch stout_sterr/${sample_id}_${mode}_cap_base_quality.out
  """
}

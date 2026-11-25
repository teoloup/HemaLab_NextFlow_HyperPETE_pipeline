process GATK_LEARN_READ_ORIENTATION {
  tag "$sample_id:$mode"
  label 'gatk'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(f1r2_tar_gz), val(mode), val(output_model)

  output:
  tuple val(sample_id), path("$output_model"), val(mode), emit: model
  path "stout_sterr/*", emit: logs

  script:
  """
  mkdir -p stout_sterr
  gatk LearnReadOrientationModel \\
    -I ${f1r2_tar_gz} \\
    -O ${output_model} \\
    > stout_sterr/${sample_id}_${mode}_learn_read_orientation.out \\
    2> stout_sterr/${sample_id}_${mode}_learn_read_orientation.err
  """
}

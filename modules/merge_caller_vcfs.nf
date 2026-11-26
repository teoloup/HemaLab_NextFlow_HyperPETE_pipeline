// Merges the normalised VCFs of every caller and UMI mode of one sample.
// input_specs are CALLER:MODE:FILE strings, umi2 inputs first.
process MERGE_CALLER_VCFS {
  tag "$sample_id"
  label 'python_custom'
  label 'small'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), val(input_specs), path(vcfs), val(output_vcf)
  path merge_script

  output:
  tuple val(sample_id), path("$output_vcf"), emit: vcf
  path "stout_sterr/*", emit: logs

  script:
  def inputs = input_specs.collect { spec -> "--input ${spec}" }.join(' ')
  def veto = params.veto_filters ? "--veto-filters ${params.veto_filters}" : ''
  // umi2 is the main evidence; strict only supports it. Variants that only
  // strict mode reports get StrictOnly and cannot pass.
  def required = params.require_umi2_call ? '--required-mode umi2' : ''
  """
  mkdir -p stout_sterr
  python ${merge_script} \\
    --sample ${sample_id} \\
    ${inputs} \\
    --min-pass-callers ${params.min_pass_callers} \\
    ${veto} \\
    ${required} \\
    --output ${output_vcf} \\
    > stout_sterr/${sample_id}_merge_caller_vcfs.out \\
    2> stout_sterr/${sample_id}_merge_caller_vcfs.err
  """
}

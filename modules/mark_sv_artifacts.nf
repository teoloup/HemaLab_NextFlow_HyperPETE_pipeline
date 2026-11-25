// Marks Manta SVs that recur across the samples of a batch, for one UMI mode.
// The marked VCFs are plain text; BGZIP_TABIX compresses them per sample.
process MARK_SV_ARTIFACTS {
  tag "cohort:$mode"
  label 'python_custom'
  label 'small'

  publishDir { "${params.outdir}/cohort" }, mode: params.publish_mode, pattern: "{sv_batch_counts_*.tsv,stout_sterr/*}"

  input:
  path vcfs
  val mode
  path mark_script

  output:
  path "marked/*_artifacts_marked.vcf", emit: vcfs
  path "sv_batch_counts_${mode}.tsv", emit: counts
  path "stout_sterr/*", emit: logs

  script:
  """
  mkdir -p marked stout_sterr
  python ${mark_script} \
    -v ${vcfs} \
    -t ${params.sv_artifact_threshold} \
    -w ${params.sv_artifact_window} \
    -r marked \
    --counts sv_batch_counts_${mode}.tsv \
    > stout_sterr/mark_sv_artifacts_${mode}.out \
    2> stout_sterr/mark_sv_artifacts_${mode}.err
  """
}

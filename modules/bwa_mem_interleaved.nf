// bwa mem on an interleaved FASTQ, set up as fgbio expects: -K for results
// that do not depend on the thread count, -Y to soft-clip supplementary
// alignments (keeps per-base consensus tags in sync), and no -M.
process BWA_MEM_INTERLEAVED {
  tag "$sample_id:$mode"
  label 'bwa'
  label 'high_cpu'

  input:
  tuple val(sample_id), path(fastq), val(mode), val(output_sam)
  path ref_files

  output:
  tuple val(sample_id), path("$output_sam"), val(mode), emit: sam
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  """
  mkdir -p stout_sterr
  bwa mem \
    -t ${task.cpus} \
    -p -K 150000000 -Y \
    ${ref_name} \
    ${fastq} \
    > ${output_sam} \
    2> stout_sterr/${sample_id}_${mode}_bwa_mem.err
  touch stout_sterr/${sample_id}_${mode}_bwa_mem.out
  """
}

process BWA_MEM {
  tag "$sample_id"
  label 'bwa'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(r1), path(r2)
  path ref_files

  output:
  tuple val(sample_id), path("${sample_id}.sam"), emit: sam
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  // -K: bwa reads the input in batches of a fixed 160 Mbp whatever the thread
  // count. It estimates the insert size per batch, and without -K a batch is
  // 10 Mbp per thread, so the alignment changed slightly with the number of
  // threads. 160 Mbp is the batch of the 16 threads the high_cpu label gets
  // on the HPC, so HPC alignments stay as they were and other machines, such
  // as the local profile with 8 threads, now give the same alignment.
  """
  mkdir -p stout_sterr
  bwa mem \\
    -M \\
    -K 160000000 \\
    -t ${task.cpus} \\
    ${ref_name} \\
    ${r1} \\
    ${r2} \\
    > ${sample_id}.sam \\
    2> stout_sterr/${sample_id}_bwa_mem.err
  touch stout_sterr/${sample_id}_bwa_mem.out
  """
}

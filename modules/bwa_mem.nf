process BWA_MEM {
  tag "$sample_id"
  label 'bwa'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(r1), path(r2)
  path ref_files

  output:
  tuple val(sample_id), path("${sample_id}_001_view.bam"), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  // -K: bwa reads the input in batches of a fixed 160 Mbp whatever the thread
  // count. It estimates the insert size per batch, and without -K a batch is
  // 10 Mbp per thread, so the alignment changed slightly with the number of
  // threads. 160 Mbp is the batch of the 16 threads the high_cpu label gets
  // on the HPC, so HPC alignments stay as they were and other machines, such
  // as the local profile with 8 threads, now give the same alignment.
  // -R gives every read a read group with the sample name (SM), which GATK
  // needs. gencore keeps it on the consensus reads and fgbio takes over its SM
  // and LB, so the BAMs need no later read-group step. LB, PL and PU are the
  // values the GATK read-group step wrote before.
  def read_group = "@RG\\tID:1\\tSM:${sample_id}\\tLB:01\\tPL:Illumina_MiSeq\\tPU:AAAAAA"
  // bwa's SAM goes straight into samtools view from the same image, so no SAM
  // file is written. samtools gets 2 threads of its own for the compression.
  """
  set -o pipefail
  mkdir -p stout_sterr
  bwa mem \\
    -M \\
    -K 160000000 \\
    -R '${read_group}' \\
    -t ${task.cpus} \\
    ${ref_name} \\
    ${r1} \\
    ${r2} \\
    2> stout_sterr/${sample_id}_bwa_mem.err \\
    | samtools view -b -@ 2 -o ${sample_id}_001_view.bam - \\
    > stout_sterr/${sample_id}_samtools_view.out \\
    2> stout_sterr/${sample_id}_samtools_view.err
  touch stout_sterr/${sample_id}_bwa_mem.out
  """
}

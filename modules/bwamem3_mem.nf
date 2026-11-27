// bwa-mem3 instead of bwa (--aligner bwa-mem3), with the options of BWA_MEM.
// bwa-mem3 writes the BAM itself, so no samtools view runs. --bam=1 compresses
// at BGZF level 1, as fgbio's --compression 1 does for the intermediate BAMs.
// The output keeps BWA_MEM's name, so the later steps and file names stay the
// same.
process BWAMEM3_MEM {
  tag "$sample_id"
  label 'bwamem3'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(r1), path(r2)
  path index_files

  output:
  tuple val(sample_id), path("${sample_id}_001_view.bam"), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  // index_files: <prefix>.bwt.2bit.64, .amb, .ann and .pac.
  def index_name = file(params.bwamem3_index ?: params.ref_file).getName()
  // -M, -K and -R as in BWA_MEM: the same 160 Mbp batches and read group.
  def read_group = "@RG\\tID:1\\tSM:${sample_id}\\tLB:01\\tPL:Illumina_MiSeq\\tPU:AAAAAA"
  """
  mkdir -p stout_sterr
  bwa-mem3 mem \\
    -M \\
    -K 160000000 \\
    -R '${read_group}' \\
    -t ${task.cpus} \\
    --bam=1 \\
    ${index_name} \\
    ${r1} \\
    ${r2} \\
    > ${sample_id}_001_view.bam \\
    2> stout_sterr/${sample_id}_bwamem3_mem.err
  touch stout_sterr/${sample_id}_bwamem3_mem.out
  """
}

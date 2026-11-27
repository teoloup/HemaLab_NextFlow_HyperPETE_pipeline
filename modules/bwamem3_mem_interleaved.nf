// bwa-mem3 instead of bwa for the fgbio consensus reads (--aligner bwa-mem3),
// with the options of BWA_MEM_INTERLEAVED (-p -K 150000000 -Y, no -M).
// bwa-mem3 writes BAM (--bam=1) instead of SAM; ZipperBams reads both.
process BWAMEM3_MEM_INTERLEAVED {
  tag "$sample_id:$mode"
  label 'bwamem3'
  label 'high_cpu'

  input:
  tuple val(sample_id), path(fastq), val(mode), val(output_bam)
  path index_files

  output:
  tuple val(sample_id), path("$output_bam"), val(mode), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  def index_name = file(params.bwamem3_index ?: params.ref_file).getName()
  """
  mkdir -p stout_sterr
  bwa-mem3 mem \\
    -t ${task.cpus} \\
    -p -K 150000000 -Y \\
    --bam=1 \\
    ${index_name} \\
    ${fastq} \\
    > ${output_bam} \\
    2> stout_sterr/${sample_id}_${mode}_bwamem3_mem.err
  touch stout_sterr/${sample_id}_${mode}_bwamem3_mem.out
  """
}

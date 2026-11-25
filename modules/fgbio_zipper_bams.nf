// Carries the read group, UMIs and other tags of the unmapped BAM onto the
// bwa alignments. For consensus reads, the per-base consensus tags are also
// reversed or reverse-complemented on minus-strand reads.
process FGBIO_ZIPPER_BAMS {
  tag "$sample_id:$mode"
  label 'fgbio'
  label 'medium'

  input:
  tuple val(sample_id), path(mapped_sam), path(unmapped_bam), val(mode), val(output_bam)
  path ref_files

  output:
  tuple val(sample_id), path("$output_bam"), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  def mem_gb = task.memory ? Math.max(1, (task.memory.toGiga() as int) - 1) : 4
  def consensus_tags = mode == 'consensus' ? '--tags-to-reverse Consensus --tags-to-revcomp Consensus' : ''
  """
  mkdir -p stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp --compression 1 --async-io ZipperBams \
    --input ${mapped_sam} \
    --unmapped ${unmapped_bam} \
    --ref ${ref_name} \
    ${consensus_tags} \
    --output ${output_bam} \
    > stout_sterr/${sample_id}_${mode}_fgbio_zipper_bams.out \
    2> stout_sterr/${sample_id}_${mode}_fgbio_zipper_bams.err
  rm -rf tmp
  """
}

// Raw FASTQ pair to an unmapped BAM with the UMIs in RX (fgbio FastqToBam),
// keeping only templates whose UMIs are on the kit list (fgbio CorrectUmis).
// The 16 HyperPETE UMIs differ in at least 2 positions, so a UMI with one
// sequencing error is equally close to several valid UMIs. CorrectUmis then
// rejects the template instead of guessing.
process FGBIO_FASTQ_TO_BAM {
  tag "$sample_id"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "{stats,stout_sterr}/*"

  input:
  tuple val(sample_id), path(r1), path(r2)
  path umi_file

  output:
  tuple val(sample_id), path("${sample_id}_fgbio_unmapped.bam"), emit: bam
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def mem_gb = task.memory ? Math.max(2, (task.memory.toGiga() as int) - 1) : 4
  def half_gb = Math.max(1, mem_gb.intdiv(2))
  """
  set -o pipefail
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${half_gb}g --tmp-dir tmp --compression 0 FastqToBam \
    --input ${r1} ${r2} \
    --read-structures ${params.fgbio_read_structure} \
    --sample ${sample_id} \
    --library ${sample_id} \
    --output /dev/stdout \
    2> stout_sterr/${sample_id}_fgbio_fastq_to_bam.err \
  | fgbio -Xmx${half_gb}g --tmp-dir tmp --compression 1 --async-io CorrectUmis \
    --input /dev/stdin \
    --output ${sample_id}_fgbio_unmapped.bam \
    --max-mismatches 1 \
    --min-distance 2 \
    --umi-files ${umi_file} \
    --metrics stats/${sample_id}_fgbio_correct_umis.txt \
    --dont-store-original-umis \
    > stout_sterr/${sample_id}_fgbio_correct_umis.out \
    2> stout_sterr/${sample_id}_fgbio_correct_umis.err
  rm -rf tmp
  """
}

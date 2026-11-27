// fgbio starts from the same fastp-trimmed alignment as gencore, with the
// mate's mapping quality (MQ) from bwa-mem3, or from samtools fixmate after
// bwa (SAMTOOLS_FIXMATE). fastp wrote
// the two UMIs at the end of each read name, R1's first (...:AAT_GTC), so
// fgbio CopyUmiFromReadName copies them into the RX tag (AAT-GTC). fgbio
// CorrectUmis then keeps a template only when both UMIs are on the kit list.
// The 16 HyperPETE UMIs differ in at least 2 positions, so a UMI with one
// sequencing error is equally close to several kit UMIs; CorrectUmis rejects
// the template instead of guessing.
process FGBIO_COPY_UMI {
  tag "$sample_id"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "{stats,stout_sterr}/*"

  input:
  tuple val(sample_id), path(bam)
  path umi_file

  output:
  tuple val(sample_id), path("${sample_id}_fgbio_umi.bam"), emit: bam
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def mem_gb = task.memory ? Math.max(2, (task.memory.toGiga() as int) - 1) : 4
  def half_gb = Math.max(1, mem_gb.intdiv(2))
  """
  set -o pipefail
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${half_gb}g --tmp-dir tmp --compression 0 CopyUmiFromReadName \\
    --input ${bam} \\
    --output /dev/stdout \\
    --umi-delimiter _ \\
    2> stout_sterr/${sample_id}_fgbio_copy_umi.err \\
  | fgbio -Xmx${half_gb}g --tmp-dir tmp --compression 1 --async-io CorrectUmis \\
    --input /dev/stdin \\
    --output ${sample_id}_fgbio_umi.bam \\
    --max-mismatches 1 \\
    --min-distance 2 \\
    --umi-files ${umi_file} \\
    --metrics stats/${sample_id}_fgbio_correct_umis.txt \\
    --dont-store-original-umis \\
    > stout_sterr/${sample_id}_fgbio_correct_umis.out \\
    2> stout_sterr/${sample_id}_fgbio_correct_umis.err
  rm -rf tmp
  """
}

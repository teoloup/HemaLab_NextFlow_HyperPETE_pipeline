// fgbio QC of a final consensus BAM: the error rate per read position and per
// substitution type (fgbio ErrorRateByReadPosition). Only bases inside the
// panel BED are counted, and positions of the germline resource (gnomAD) are
// skipped, so germline variants do not count as errors. All 12 substitution
// types are kept (--collapse false), in the read's own orientation, so T>C and
// A>G are reported apart. Reads with mapping quality below 20 and soft-clipped
// bases are not counted.
process FGBIO_ERROR_RATE {
  tag "$sample_id:$mode"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: "{stats,stout_sterr}/*"

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode)
  path ref_files
  path bed_file
  path germline_resource_files

  output:
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  def dict_name = file(params.ref_dict ?: params.ref_file.toString().replaceFirst(/\.(fa|fasta)$/, '.dict')).getName()
  def germline_name = file(params.germline_resource).getName()
  def mem_gb = task.memory ? Math.max(1, (task.memory.toGiga() as int) - 1) : 4
  """
  mkdir -p stats stout_sterr
  # Interval list for fgbio: the reference dictionary as header, then the BED
  # targets with 1-based starts.
  grep -v '^@PG' ${dict_name} > panel.interval_list
  awk 'BEGIN { OFS = "\\t" } !/^(track|browser|#)/ && NF >= 3 { print \$1, \$2 + 1, \$3, "+", "target_" NR }' \\
    ${bed_file} >> panel.interval_list
  fgbio -Xmx${mem_gb}g ErrorRateByReadPosition \\
    --input ${bam} \\
    --ref ${ref_name} \\
    --intervals panel.interval_list \\
    --variants ${germline_name} \\
    --collapse false \\
    --output stats/${sample_id}_${mode}_fgbio_error_rate \\
    > stout_sterr/${sample_id}_${mode}_fgbio_error_rate.out \\
    2> stout_sterr/${sample_id}_${mode}_fgbio_error_rate.err
  """
}

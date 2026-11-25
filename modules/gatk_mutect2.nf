process GATK_MUTECT2 {
  tag "$sample_id:$mode"
  label 'gatk'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode), val(output_vcf), val(output_bamout)
  path ref_files
  path bed_file
  path panel_of_normals_files
  path germline_resource_files

  output:
  tuple val(sample_id), path("$output_vcf"), path("${output_vcf}.tbi"), path("${output_vcf}.stats"), val(mode), emit: vcf
  tuple val(sample_id), path("*_f1r2.tar.gz"), val(mode), emit: f1r2
  path "$output_bamout", emit: bamout
  path "${output_bamout}.bai", emit: bamout_bai
  path "stout_sterr/*", emit: logs

  script:
  def bamout_gatk_bai = output_bamout.replaceAll(/\.bam$/, '') + '.bai'
  // F1R2 counts feed LearnReadOrientationModel.
  def f1r2_name = output_vcf.replaceAll(/\.vcf\.gz$/, '') + '_f1r2.tar.gz'
  def ref_name = file(params.ref_file).getName()
  def pon_name = mode == 'strict' ? file(params.pon_umi4).getName() : file(params.pon_umi2).getName()
  def germline_name = file(params.germline_resource).getName()
  """
  mkdir -p stout_sterr
  gatk Mutect2 \\
    -tumor ${sample_id} \\
    -R ${ref_name} \\
    -I ${bam} \\
    -O ${output_vcf} \\
    -L ${bed_file} \\
    -bamout ${output_bamout} \\
    --create-output-bam-index true \\
    --af-of-alleles-not-in-resource 0.00003125 \\
    --native-pair-hmm-threads ${task.cpus} \\
    --dont-use-soft-clipped-bases true \\
    --max-reads-per-alignment-start 0 \\
    --panel-of-normals ${pon_name} \\
    --germline-resource ${germline_name} \\
    --f1r2-tar-gz ${f1r2_name} \\
    > stout_sterr/${sample_id}_${mode}_mutect2.out \\
    2> stout_sterr/${sample_id}_${mode}_mutect2.err

  # GATK names the bamout index <name>.bai; rename it to <name>.bam.bai
  # to match the other BAM indexes in the output directory.
  if [ -f "${bamout_gatk_bai}" ] && [ ! -f "${output_bamout}.bai" ]; then
    mv "${bamout_gatk_bai}" "${output_bamout}.bai"
  fi
  """
}

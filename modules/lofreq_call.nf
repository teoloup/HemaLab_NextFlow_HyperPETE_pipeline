// LoFreq following its documented preprocessing for Illumina data:
// Viterbi realignment, sorting, Dindel indel qualities, then calling.
// GATK BQSR is not used: it is not recommended for small panels.
process LOFREQ_CALL {
  tag "$sample_id:$mode"
  label 'lofreq'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode), val(output_vcf)
  path ref_files
  path bed_file
  path known_sites

  output:
  tuple val(sample_id), path("$output_vcf"), val(mode), emit: vcf
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  // Source quality: reads with two or more mismatches, a sign of mismapping,
  // count less. Mismatches at known variant positions (gnomAD) are not counted.
  def src_qual = params.lofreq_source_quality ? "--src-qual --ign-vcf ${known_sites}" : ''
  def prefix = "${sample_id}_${mode}"
  """
  mkdir -p stout_sterr

  lofreq viterbi -f ${ref_name} ${bam} \\
    2> stout_sterr/${prefix}_lofreq_viterbi.err \\
    | samtools sort -@ ${task.cpus} -o ${prefix}_viterbi.bam - \\
    2> stout_sterr/${prefix}_lofreq_sort.err

  lofreq indelqual --dindel -f ${ref_name} \\
    -o ${prefix}_indelqual.bam ${prefix}_viterbi.bam \\
    > stout_sterr/${prefix}_lofreq_indelqual.out \\
    2> stout_sterr/${prefix}_lofreq_indelqual.err
  samtools index ${prefix}_indelqual.bam

  lofreq call-parallel --pp-threads ${task.cpus} \\
    -f ${ref_name} \\
    -l ${bed_file} \\
    --call-indels \\
    ${src_qual} \\
    -o ${output_vcf} \\
    ${prefix}_indelqual.bam \\
    > stout_sterr/${prefix}_lofreq_call.out \\
    2> stout_sterr/${prefix}_lofreq_call.err

  # The realigned BAMs are only needed for calling.
  rm -f ${prefix}_viterbi.bam ${prefix}_indelqual.bam ${prefix}_indelqual.bam.bai
  """
}

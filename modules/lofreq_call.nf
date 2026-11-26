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
  // fgbio consensus reads carry a per-base tag 'ad' (the depth of one strand).
  // LoFreq keeps its own deletion alignment quality in a tag of that name (and
  // the insertion one in 'ai') and uses such a tag when it finds one, so it
  // would call no deletions. In fgbio mode both tags are removed first.
  def strip_tags = params.consensus == 'fgbio'
  def lofreq_input = strip_tags ? "${prefix}_input.bam" : "${bam}"
  def strip_cmd = strip_tags ? "samtools view -b -@ ${task.cpus} --remove-tag ad,ai -o ${prefix}_input.bam ${bam} 2> stout_sterr/${prefix}_remove_tags.err" : ''
  """
  mkdir -p stout_sterr
  ${strip_cmd}

  lofreq viterbi -f ${ref_name} ${lofreq_input} \\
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
  rm -f ${prefix}_input.bam ${prefix}_viterbi.bam ${prefix}_indelqual.bam ${prefix}_indelqual.bam.bai
  """
}

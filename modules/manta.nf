// Manta structural variant calling in tumor-only mode on a targeted panel.
// Manta scores events of 50 bp and longer; shorter candidates are only in
// the candidateSmallIndels file.
process MANTA_TUMOR_ONLY {
  tag "$sample_id:$mode"
  label 'manta'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode), val(output_prefix)
  path ref_files
  tuple path(call_regions), path(call_regions_tbi)

  output:
  tuple val(sample_id), path("${output_prefix}_tumorSV.vcf.gz"), path("${output_prefix}_tumorSV.vcf.gz.tbi"), val(mode), emit: sv
  path "${output_prefix}_candidate*.vcf.gz*", emit: candidates
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  def mem_gb = task.memory ? Math.max(2, task.memory.toGiga() as int) : 8
  """
  mkdir -p stout_sterr
  configManta.py \\
    --tumorBam ${bam} \\
    --referenceFasta ${ref_name} \\
    --exome \\
    --callRegions ${call_regions} \\
    --runDir manta_run \\
    > stout_sterr/${sample_id}_${mode}_manta_config.out \\
    2> stout_sterr/${sample_id}_${mode}_manta_config.err

  manta_run/runWorkflow.py -m local -j ${task.cpus} -g ${mem_gb} \\
    > stout_sterr/${sample_id}_${mode}_manta_run.out \\
    2> stout_sterr/${sample_id}_${mode}_manta_run.err

  for f in tumorSV candidateSV candidateSmallIndels; do
    cp manta_run/results/variants/\${f}.vcf.gz ${output_prefix}_\${f}.vcf.gz
    cp manta_run/results/variants/\${f}.vcf.gz.tbi ${output_prefix}_\${f}.vcf.gz.tbi
  done
  cp manta_run/results/stats/alignmentStatsSummary.txt stout_sterr/${sample_id}_${mode}_manta_alignment_stats.txt 2>/dev/null || true

  # The run folder holds large intermediate files.
  rm -rf manta_run
  """
}

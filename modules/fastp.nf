// fastp cuts the 3-base UMI and the 3 bases after it (--umi_skip 3) from the
// start of each read before any trimming, and writes the two UMIs at the end
// of the read name, R1's first and without a prefix (...:AAT_GTC). gencore
// reads them from there, and fgbio CopyUmiFromReadName copies them into RX.
process FASTP {
  tag "$sample_id"
  label 'fastp'
  label 'high_cpu'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode

  input:
  tuple val(sample_id), path(r1), path(r2)

  output:
  tuple val(sample_id), path("${sample_id}_R1_trimmed.fastq.gz"), path("${sample_id}_R2_trimmed.fastq.gz"), emit: reads
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  // -Q switches off the read filter on base qualities, so no pair is dropped
  // for low quality. -3 -W 5 trims the 3' end in 5-base windows whose mean
  // quality is below 20 (fastp's --cut_mean_quality default). -l 50 drops a
  // pair when a read is shorter than 50 bp after trimming.
  """
  mkdir -p stats stout_sterr
  fastp \\
    -i ${r1} -I ${r2} \\
    -o ${sample_id}_R1_trimmed.fastq.gz -O ${sample_id}_R2_trimmed.fastq.gz \\
    -Q --umi --umi_loc per_read --umi_len 3 \\
    --detect_adapter_for_pe \\
    --umi_skip 3 \\
    --thread ${task.cpus} \\
    -g -W 5 -x -3 -l 50 -c \\
    -j stats/${sample_id}_fastp.json \\
    -h stats/${sample_id}_fastp.html \\
    > stout_sterr/${sample_id}_fastp.out \\
    2> stout_sterr/${sample_id}_fastp.err
  """
}

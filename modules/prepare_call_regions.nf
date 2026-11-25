// Manta takes its call regions as a bgzipped, tabix-indexed BED.
process PREPARE_CALL_REGIONS {
  tag "call_regions"
  label 'htslib'
  label 'small'

  input:
  path bed_file

  output:
  tuple path("call_regions.bed.gz"), path("call_regions.bed.gz.tbi"), emit: regions

  script:
  """
  cut -f1-3 ${bed_file} | sort -k1,1 -k2,2n | bgzip -c > call_regions.bed.gz
  tabix -p bed call_regions.bed.gz
  """
}

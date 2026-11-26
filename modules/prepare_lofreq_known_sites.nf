// Known variant positions for LoFreq source quality. LoFreq gives less weight
// to reads with two or more mismatches, a sign of mismapping, and does not count
// mismatches at the positions listed here. They come from the germline resource
// (gnomAD). LoFreq reads VCF lines into an 8 kB buffer and gnomAD lines, with all
// their annotations, are far longer, so only CHROM, POS, REF and ALT of the sites
// in the panel are kept.
process PREPARE_LOFREQ_KNOWN_SITES {
  tag "known_sites"
  label 'bcftools'
  label 'small'

  input:
  path germline_resource_files
  path bed_file

  output:
  path "lofreq_known_sites.vcf", emit: vcf
  path "stout_sterr/*", emit: logs

  script:
  def germline_name = file(params.germline_resource).getName()
  // -R jumps to the panel regions through the tabix index; without one, -T reads the whole file.
  def region_opt = file("${params.germline_resource}.tbi").exists() ? '-R' : '-T'
  """
  mkdir -p stout_sterr
  printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > lofreq_known_sites.vcf
  bcftools view -H ${region_opt} ${bed_file} ${germline_name} \\
    2> stout_sterr/lofreq_known_sites_bcftools.err \\
    | awk 'BEGIN { OFS = "\\t" } !seen[\$1 ":" \$2 ":" \$4 ":" \$5]++ { print \$1, \$2, ".", \$4, \$5, ".", ".", "." }' \\
    >> lofreq_known_sites.vcf
  sites=\$(grep -vc '^#' lofreq_known_sites.vcf || true)
  echo "Known sites in the panel: \${sites}" > stout_sterr/lofreq_known_sites.out
  if [ "\${sites}" -eq 0 ]; then
    echo "No germline resource sites fall in ${bed_file}; check that the contig names match." >&2
    exit 1
  fi
  """
}

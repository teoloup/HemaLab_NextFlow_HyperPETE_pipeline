// Overlapping mates of a read pair read the same bases of one molecule.
// VarDict and LoFreq count both mates, so one molecule shows as two alt reads;
// Mutect2 counts the pair once. fgbio ClipBam hard-clips about half of the
// overlap from each mate, so the overlap is read once. The clipped BAMs are
// only used for calling and are not published.

// ClipBam needs the reads grouped by name. gencore now and then gives two
// consensus R1s, or two R2s, the same name (about 1 in 10,000 names), which
// ClipBam rejects, so every copy after the first gets :dupN appended and
// becomes its own single-read template.
process SORT_BY_NAME {
  tag "$sample_id:$mode"
  label 'samtools'
  label 'medium'

  input:
  tuple val(sample_id), path(bam), path(bai), val(mode)

  output:
  tuple val(sample_id), path("${sample_id}_${mode}_by_name.bam"), val(mode), emit: bam
  path "stout_sterr/*", emit: logs

  script:
  """
  set -o pipefail
  mkdir -p stout_sterr
  samtools sort -n -@ ${task.cpus} -O sam ${bam} \\
    2> stout_sterr/${sample_id}_${mode}_sort_by_name.err \\
    | perl -ne 'if (/^@/) { print; next } @f = split /\\t/, \$_, 3; if ((\$f[1] & 0x900) == 0) { if (\$f[0] ne \$n) { \$n = \$f[0]; %s = () } \$r = (\$f[1] & 0x40) ? 1 : ((\$f[1] & 0x80) ? 2 : 0); if (\$s{\$r}++) { \$f[0] .= ":dup" . (\$s{\$r} - 1); \$d++; \$_ = join("\\t", @f) } } print; END { print STDERR "Renamed duplicate mates: ", \$d + 0, "\\n" }' \\
    2> stout_sterr/${sample_id}_${mode}_rename_duplicate_mates.out \\
    | samtools view -b -@ ${task.cpus} -o ${sample_id}_${mode}_by_name.bam - \\
    2> stout_sterr/${sample_id}_${mode}_by_name_view.err
  """
}

// ClipBam holds the reference in memory (about 3 GB for hg38) and writes a
// coordinate-sorted BAM with its index.
process FGBIO_CLIP_OVERLAPS {
  tag "$sample_id:$mode"
  label 'fgbio'
  label 'medium'

  publishDir { "${params.outdir}/${sample_id}" }, mode: params.publish_mode, pattern: 'stats/*'

  input:
  tuple val(sample_id), path(bam), val(mode), val(output_bam)
  path ref_files

  output:
  tuple val(sample_id), path("$output_bam"), path("${output_bam}.bai"), emit: indexed_bam
  path "stats/*", emit: stats
  path "stout_sterr/*", emit: logs

  script:
  def ref_name = file(params.ref_file).getName()
  def mem_gb = task.memory ? Math.max(1, (task.memory.toGiga() as int) - 1) : 4
  def fgbio_index = output_bam.replaceAll(/\.bam$/, '.bai')
  """
  mkdir -p stats stout_sterr tmp
  fgbio -Xmx${mem_gb}g --tmp-dir tmp --compression 1 --async-io ClipBam \\
    --input ${bam} \\
    --output ${output_bam} \\
    --ref ${ref_name} \\
    --clip-overlapping-reads true \\
    --clipping-mode Hard \\
    --sort-order Coordinate \\
    --metrics stats/${sample_id}_${mode}_clip_overlaps.txt \\
    > stout_sterr/${sample_id}_${mode}_fgbio_clip_bam.out \\
    2> stout_sterr/${sample_id}_${mode}_fgbio_clip_bam.err
  mv ${fgbio_index} ${output_bam}.bai
  rm -rf tmp
  """
}

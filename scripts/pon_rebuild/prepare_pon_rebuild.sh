#!/usr/bin/env bash
set -euo pipefail

base="/mnt/beegfs/tloupis/HematologyNGS/HyperPetePanel_v0200567846"
outroot="${1:-$base/PoN_rebuild_$(date +%Y%m%d_%H%M%S)}"

mkdir -p "$outroot"/{lists,mutect2_umi2,mutect2_umi4,norm_umi2,norm_umi4,gdb,pon,logs}
mkdir -p /mnt/beegfs/tloupis/slurmstout

# The final BAMs of each sample. Pipeline versions with the GATK read-group
# step wrote <sample>_005_RG.bam and <sample>_005_RG_strict.bam; later versions
# set the read group at bwa and keep <sample>_004_umi_merged_st_sort.bam and
# <sample>_004_umi_merged_strict_st_sort.bam. Where an old run kept both, the
# 005_RG BAM is used: the old 004 BAMs have no read group.
final_bams() {
  local old_suffix=$1 new_suffix=$2
  find "$base"/analysis/2025 "$base"/analysis/2026 \
    -type f -name "*${old_suffix}" -o -type f -name "*${new_suffix}" \
    | awk -v old="$old_suffix" -v new="$new_suffix" '
        {
          if (substr($0, length($0) - length(old) + 1) == old) {
            key = substr($0, 1, length($0) - length(old)); rank = 1
          } else {
            key = substr($0, 1, length($0) - length(new)); rank = 2
          }
          if (!(key in best) || rank < best_rank[key]) { best[key] = $0; best_rank[key] = rank }
        }
        END { for (key in best) print best[key] }' \
    | sort
}

final_bams _005_RG.bam _004_umi_merged_st_sort.bam > "$outroot/lists/umi2_bams.txt"
final_bams _005_RG_strict.bam _004_umi_merged_strict_st_sort.bam > "$outroot/lists/umi4_bams.txt"

echo "$outroot" > "$outroot/OUTROOT.txt"
echo "PoN rebuild output root:"
echo "$outroot"
echo
wc -l "$outroot/lists/"*.txt


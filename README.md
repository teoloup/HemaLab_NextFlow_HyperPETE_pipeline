# Hematology Nextflow Pipeline

This is the DSL2 Nextflow implementation of the HyperPETE hematology workflow.

## Layout

- `main.nf`: pipeline orchestrator.
- `modules/`: one module per command/tool stage.
- `modules/fastqc.nf`: FastQC module used before and after trimming.
- `conf/containers.config`: pinned container images.
- `assets/`: example parameter files.
- `bin/gencore_multiqc_custom.py`: small helper used to add GenCore and pipeline links to MultiQC.
- `bin/merge_caller_vcfs.py`: merges the caller VCFs of both UMI modes into one VCF (Python standard library only).
- `bin/mark_sv_artifacts.py`: marks Manta SVs that recur across the samples of a batch (Python standard library only).
- `tests/`: unit tests for the merge and SV marking scripts, run with `python3 -m unittest discover -s tests`.
- `conf/local_test.config`: resource caps for workstation test runs (`-profile docker,local_test`).
- `assets/hyperpete_umis.txt`: the 16 KAPA HyperPETE UMIs, used by fgbio CorrectUmis.
- `docs/pipeline_metro.drawio`: metro-map overview of the workflow (draw.io source of `docs/pipeline_metro.svg`).
- `multiqc_config.yaml`: MultiQC configuration.

## Run Example

```bash
nextflow run main.nf \
  -profile docker \
  -params-file assets/default.hpc.params.yml \
  --fastq_dir /path/to/fastqs \
  --outdir /path/to/results \
  --cleanup_work false \
  --bed_file /path/to/panel.bed
```

Switch runtime with `-profile singularity` or `-profile apptainer`.

## Alignment

fastp trims the reads and `--aligner` picks the aligner:

- `bwa` (default): bwa mem 0.7.17, piped into `samtools view` in the same image, so no SAM file is written.
- `bwa-mem3`: [bwa-mem3](https://bwa-mem3.readthedocs.io/en/latest/), Fulcrum Genomics' faster successor of bwa-mem2, with the same command line. It writes the BAM itself (`--bam=1`), so no samtools runs.

Both align the raw reads with `-M`, `-K 160000000` (batches of a fixed 160 Mbp, so the result does not depend on the thread count) and `-R` with the sample's read group, and both write `<sample>_001_view.bam`. With `--consensus fgbio`, the same aligner also aligns the consensus reads.

On a test sample, bwa-mem3 0.18.0 wrote the same records as bwa 0.7.17, with two tags added: `MQ` (the mate's mapping quality) and bwa-mem3's own `HN`. The calls of both consensus routes were the same, and the alignment took about half the time. The pipeline keeps bwa-mem3's default output; because it carries `MQ`, the fgbio route needs no samtools fixmate with bwa-mem3. `--compat=bwa-mem2` would drop the two tags and give bwa's records byte for byte.

bwa-mem3 has its own index: `<prefix>.bwt.2bit.64` with `.amb`, `.ann` and `.pac`. For the same FASTA the last three are byte-identical to bwa's, so the two indexes can share a folder: next to a bwa index, `bwa-mem3 index <ref_file>` only adds `<ref_file>.bwt.2bit.64` (10 GB for hg38). `--bwamem3_index` gives another prefix (default: `--ref_file`). With bwa-mem3 the bwa index files are not needed. For hg38, bwa-mem3 holds about 10 GB of index in memory (about 14.5 GB with 16 threads) and needs a CPU with AVX2.

## UMI Consensus

Each sample gets two consensus BAMs: umi2 (molecules seen in at least 2 read pairs) and strict (duplex only, both strands seen). `--consensus` picks the tool:

Both tools start from the same fastp-trimmed alignment. fastp cuts the 3-base UMI and the next 3 bases from the start of each read, before any trimming, and writes the two UMIs at the end of the read name, R1's first and without a prefix (`...:AAT_GTC`).

- `gencore` (default) reads the UMIs from the read names.
- `fgbio` follows the [fgbio best-practice pipeline](https://github.com/fulcrumgenomics/fgbio/blob/main/docs/best-practice-consensus-pipeline.md) from the grouping step on.

The fgbio path runs these steps:

1. With bwa, `samtools fixmate` adds the mate's mapping quality (`MQ`), which `GroupReadsByUmi` needs and bwa does not write. It runs on bwa's output, where the reads of a pair are still next to each other. bwa-mem3 writes `MQ` itself, so with `--aligner bwa-mem3` this step does not run. The read group with the sample name comes from the aligner (`-R`), and the consensus reads inherit it.
2. `CopyUmiFromReadName --umi-delimiter _` copies the UMI pair from the read name into `RX` (`AAT_GTC` becomes `AAT-GTC`).
3. `CorrectUmis` keeps a read pair only when both 3-base UMIs are on the kit list, `assets/hyperpete_umis.txt` (the 16 UMIs of the KAPA HyperPETE guide). The 16 UMIs differ in at least 2 positions, so a UMI with one sequencing error is equally close to several kit UMIs; CorrectUmis drops such pairs instead of guessing.
4. `GroupReadsByUmi --strategy Paired` groups both strands of each molecule. It drops secondary and supplementary records, so the `bwa mem -M` of the shared alignment does not matter here.
5. `CallDuplexConsensusReads` runs once (`--fgbio_consensus_args`). Its reads are unaligned, so `bwa mem -p -K 150000000 -Y` (or bwa-mem3 with the same options) and `ZipperBams` align them again; `-Y` soft-clips supplementary alignments, which keeps the per-base consensus tags in step with the bases.
6. `FilterConsensusReads` runs once per mode:

| Mode | Parameter | Default |
|---|---|---|
| umi2 | `--fgbio_umi2_filter` | `--min-reads 2 1 0 --min-base-quality 30 --max-base-error-rate 0.2` |
| strict | `--fgbio_strict_filter` | `--min-reads 2 1 1 --min-base-quality 30 --max-base-error-rate 0.1 --require-single-strand-agreement true` |

`--min-reads` takes the total, the better strand and the other strand. The 0 in the umi2 rule keeps single-strand molecules of 2 or more reads, like gencore `-s 2`. The base error rates match the gencore ratio thresholds of 0.8 and 0.9. Unlike gencore, fgbio computes each consensus base quality from the raw reads, which LoFreq uses directly. Duplex bases reach Q90, the two strand qualities added up. Manta reads qualities only up to Q70, so in fgbio mode `CAP_BASE_QUALITY` gives Manta a copy with qualities capped at Q70; the small-variant callers keep fgbio's values.

fgbio writes its metrics to `stats/`: UMI correction (`*_fgbio_correct_umis.txt`), family sizes, grouping, consensus calling and duplex metrics (`*_fgbio_duplex.*`). `FGBIO_ERROR_RATE` adds the error rate per read position and substitution type of the final umi2 and strict BAMs (`*_umi2_fgbio_error_rate.error_rate_by_read_position.txt` and `.pdf`, and the same for strict): only bases inside the panel BED count, positions of `--germline_resource` are skipped, and all 12 substitution types are kept in the read's own orientation, so T>C and A>G are reported apart. In fgbio mode, MultiQC gets these files instead of the gencore reports. Both modes share fastp, FastQC, the alignment, flagstat and the coverage before consensus.

## Variant Calling and Merge

Each UMI mode (umi2 and strict) is called with three callers:

- **Mutect2**, tumor-only with the mode's panel of normals and the germline resource. Mutect2 also writes F1R2 counts; `LearnReadOrientationModel` turns them into priors that `FilterMutectCalls` uses (`--ob-priors`).
- **VarDict** at 1% allele fraction.
- **LoFreq**: Viterbi realignment, sorting, Dindel indel qualities, then `lofreq call-parallel --call-indels` on the panel BED. GATK BQSR is not used because it is not recommended for small panels. With `--lofreq_source_quality` (default true), LoFreq also uses source quality: reads with two or more mismatches or indels, a sign of mismapping, count less, and mismatches at known variant positions are not counted. `PREPARE_LOFREQ_KNOWN_SITES` takes those positions from `--germline_resource` (gnomAD), cut to the panel BED and to the CHROM, POS, REF and ALT columns, because LoFreq cannot read the long annotated gnomAD lines. In fgbio mode the LoFreq step first removes the read tags `ad` and `ai`: fgbio stores a per-base strand depth in `ad`, and LoFreq would take it for its own deletion alignment quality and call no deletions.

Where the two mates of a read pair overlap, they read the same bases of one molecule. Mutect2 counts such a pair once, but VarDict and LoFreq count both mates, so one molecule shows as two alt reads. With `--clip_overlaps` (on by default; `--clip_overlaps false` turns it off), `SORT_BY_NAME` and `FGBIO_CLIP_OVERLAPS` give VarDict and LoFreq BAMs in which fgbio ClipBam has hard-clipped the overlaps; the clipping metrics go to `stats/`. gencore now and then gives two consensus R1s, or two R2s, the same name, which ClipBam rejects, so the later copies get `:dupN` appended to their name first.

All caller VCFs go through `bcftools norm -m -`, then `bin/merge_caller_vcfs.py` merges the six VCFs of a sample into `<sample>_umi2_and_strict_merged.vcf`. Records are matched on CHROM, POS, REF and ALT; variants that callers write differently, such as complex VarDict calls, are not matched. The merged record keeps everything and adds comparable summaries:

- `FORMAT GT:AD:AF:DP:SB` come first: means across the callers of the umi2 mode, or strict if umi2 did not call the variant (`INFO/CORE_MODE`). AF is alt / (ref + alt) from each caller's counts.
- `U2_*` and `ST_*` FORMAT fields hold the same means per UMI mode, plus a strand odds ratio (`SOR`).
- `MT_U2_*`, `VD_U2_*`, `LF_U2_*` (and `_ST_` for strict) hold each caller's harmonised AD, VAF, DP, SB and SOR, all its native FORMAT and INFO fields, its FILTER and its QUAL.
- `INFO/CALLERS`, `NCALLERS`, `NPASS` and their per-mode versions say who called the variant and who passed it. `INFO/MPOS` is the mean read position of Mutect2 MPOS and VarDict PMEAN.
- `INFO/CALLER_FLAGS` lists every filter a caller applied, with caller and mode, for example `MT_U2:strand_bias|weak_evidence,VD_ST:p8` (MT Mutect2, VD VarDict, LF LoFreq; U2 umi2, ST strict). It is absent when every caller reported PASS.
- `FILTER` is `PASS` when at least `--min_pass_callers` callers (default 2) report PASS in some UMI mode, unless a caller applied a filter in `--veto_filters`. The default veto list is Mutect2's `panel_of_normals`, which VarDict and LoFreq cannot check; a vetoed record shows that filter. Other caller filters, Mutect2's `germline` among them, do not block PASS and stay listed in `CALLER_FLAGS`. Without enough passing callers, `FILTER` is `LowCallerSupport` followed by the filters the callers applied.
- With `--require_umi2_call` (default true), PASS also needs at least one caller to report the variant in umi2 mode, with any FILTER. umi2 is the main evidence and strict only supports it: a variant that only strict mode reports gets `StrictOnly` and cannot pass. Strict mode keeps only duplex molecules, so its depth is low and a single molecule can already read as 1 to 2% VAF.

**Manta** runs tumor-only in `--exome` mode on both UMI modes, restricted to the panel BED, and writes `<sample>_Manta[_strict]_tumorSV.vcf.gz`. Manta only scores events of 50 bp or longer; shorter candidates, which include many FLT3-ITDs, appear only in the `candidateSmallIndels` file.

Like `MARK_ARTIFACTS` for small variants, `bin/mark_sv_artifacts.py` flags SVs that recur across the batch, which points to systematic errors. It runs once per UMI mode on all tumor SV VCFs of the run. Two SVs count as the same event when they share SVTYPE and chromosome and each breakpoint lies within `--sv_artifact_window` bp (default 10) of the other, after adding the CIPOS and CIEND intervals Manta reports. Breakends must also join the same mate chromosome with the same orientation, and insertions of known length must be within 20% of each other. Every record gets `INFO/SVBatchCount`. Records found in at least `--sv_artifact_threshold` of the batch (default 0.5), and in at least 2 samples, also get `MarkedArtifact` and `ArtifactFreqInBatch`. The output is `<sample>_Manta[_strict]_tumorSV_artifacts_marked.vcf.gz` in the sample folder, and `cohort/sv_batch_counts_<mode>.tsv` lists every SV seen in 2 or more samples.

## Optional Stages

Every stage runs by default. These switches turn stages off:

| Switch | Effect |
|---|---|
| `--skip_lofreq` | Merge Mutect2 and VarDict only |
| `--skip_manta` | No structural variant calling |
| `--skip_cnvkit` | No CNVkit; `--cnvkit_reference` is not needed |
| `--skip_annotation` | No ANNOVAR, add_dpaf or stats summary; `--annovar_dbs_dir` is not needed |
| `--skip_mark_artifacts` | No cohort artifact marking of small variants or Manta SVs |
| `--skip_multiqc` | No MultiQC report |

## Local Test Run

On a Windows workstation, run Nextflow inside WSL2 with Docker Desktop's WSL integration. `conf/local_test.config` caps CPUs and memory for a machine with about 12 GB available to WSL, and gives GATK's Java 75% of each container's memory limit.

```bash
nextflow run main.nf \
  -profile docker,local_test \
  -params-file local_test.params.yml \
  --skip_cnvkit --skip_annotation --skip_mark_artifacts --skip_multiqc \
  --work_dir /mnt/e/nf_work \
  -resume
```

Keep the repository checked out with LF line endings (`.gitattributes` enforces this): bash inside the containers fails on CRLF scripts.

The profile runs containers as the WSL user with root's group added, so the work folder can be deleted without root while gencore can still open its binary.

bwa-mem3's hg38 index needs about 9.9 GiB of memory, more than WSL has free there. Local runs use a copy with a coarser suffix-array sampling, made with `bwa-mem3 re-sa -u 6`: one sample in 64 instead of 8, the same alignments with slower position lookups, and 6.7 GB on disk. It peaks at about 9 GiB with 8 threads, and the profile gives bwa-mem3 all of the executor's memory, so it runs alone:

```bash
mkdir /mnt/e/bwa3_u6
cp hg38.filtered.fa.bwt.2bit.64 hg38.filtered.fa.amb hg38.filtered.fa.ann hg38.filtered.fa.pac /mnt/e/bwa3_u6/
bwa-mem3 re-sa -u 6 /mnt/e/bwa3_u6/hg38.filtered.fa
nextflow run main.nf -profile docker,local_test ... --aligner bwa-mem3 --bwamem3_index /mnt/e/bwa3_u6/hg38.filtered.fa
```

For a small local germline resource, subset gnomAD on the HPC with both panel BEDs. The primary targets reach up to 919 bp outside the capture regions in 14 places, so a capture-only subset misses some sites:

```bash
cat Hyper_Hema_primary_targets.bed Hyper_Hema_capture.bed | cut -f1-3 | sort -k1,1 -k2,2n > panel_union.bed
bcftools view -R panel_union.bed -Oz -o gnomad_panel.vcf.gz gnomad.exomes.r2.1.1.sites.liftover_grch38.vcf.gz
tabix -p vcf gnomad_panel.vcf.gz
```

## Output Model

Each sample publishes into:

```text
results/
  SAMPLE/
    stout_sterr/
    stats/
    cnvkit/
    ...
```

By default, task execution happens under:

```text
<outdir>/work/
```

Keep `cleanup_work: false` while testing so failed/intermediate task directories remain inspectable and `-resume` can work. After validating the pipeline, use `--cleanup_work true` to remove successful work directories automatically at the end of a successful run.

Global artifact-marking outputs are published under:

```text
results/
  cohort/
    stout_sterr/
    marked_artifacts/
```

Every process writes explicit `.out` and `.err` logs into `stout_sterr`, in addition to Nextflow's native `.command.*` files in `work/`.

The pipeline uses `errorStrategy = 'terminate'`, so a failed sample stops the workflow before cohort artifact marking. `MAKE_VCF_LIST` also checks that final merged VCFs exist and fails with a clear error if none are available.

## Pipeline Graph

![Pipeline metro map](docs/pipeline_metro.svg)

The metro map shows the two consensus routes: gencore (the default, red) and
fgbio (`--consensus fgbio`, yellow) share the preprocessing and every step after
the final BAMs. Its source is `docs/pipeline_metro.drawio`; edit it in draw.io
(desktop, web or the VS Code extension) and export it again:

```bash
drawio -x -f svg --svg-theme light -o docs/pipeline_metro.svg docs/pipeline_metro.drawio
```

## Important Output Cleanup

Use `--keep-important true` to prune each sample directory after a successful run. The cleanup keeps the final annotated CSV, final merged VCF and its index, normalized caller VCFs (Mutect2, VarDict, LoFreq) and indexes, Manta tumor SV VCFs and their marked versions, the final consensus BAMs (`*_004_umi_merged_st_sort.bam`, `*_004_umi_merged_strict_st_sort.bam`) and indexes, Mutect bamouts and their indexes, `stats/`, `cnvkit/`, and `stout_sterr/`.

## Containers

Container images are pinned in `conf/containers.config` by digest, without a `docker://` prefix. Docker needs the plain name; Singularity and Apptainer get the prefix added by Nextflow. Custom images are expected to be pulled from Docker Hub by digest; Docker build contexts and original tool sources are intentionally not included in this repository.

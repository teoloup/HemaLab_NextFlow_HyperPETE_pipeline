# Hematology Nextflow Pipeline

This is the DSL2 Nextflow implementation of the HyperPETE hematology workflow.

## Layout

- `main.nf`: pipeline orchestrator.
- `modules/`: one module per command/tool stage.
- `modules/fastqc.nf`: FastQC module used before and after trimming.
- `conf/containers.config`: pinned container images.
- `assets/`: example parameter files.
- `bin/gencore_multiqc_custom.py`: small helper used to add GenCore and pipeline links to MultiQC.
- `conf/local_test.config`: resource caps for workstation test runs (`-profile docker,local_test`).
- `docs/pipeline_overview.dot`: simplified Graphviz overview of the workflow.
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

## Variant Calling

Each UMI mode (umi2 and strict) is called with three callers:

- **Mutect2**, tumor-only with the mode's panel of normals and the germline resource. Mutect2 also writes F1R2 counts; `LearnReadOrientationModel` turns them into priors that `FilterMutectCalls` uses (`--ob-priors`).
- **VarDict** at 1% allele fraction.
- **LoFreq**: Viterbi realignment, sorting, Dindel indel qualities, then `lofreq call-parallel --call-indels` on the panel BED. GATK BQSR is not used because it is not recommended for small panels. With `--lofreq_dbsnp`, LoFreq also computes source quality while ignoring known SNPs.

## Optional Stages

Every stage runs by default. These switches turn stages off:

| Switch | Effect |
|---|---|
| `--skip_lofreq` | No LoFreq calls |
| `--skip_cnvkit` | No CNVkit; `--cnvkit_reference` is not needed |
| `--skip_annotation` | No ANNOVAR, add_dpaf or stats summary; `--annovar_dbs_dir` is not needed |
| `--skip_mark_artifacts` | No cohort artifact marking |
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

The raw Nextflow DAG is very detailed, so this repository includes a simplified
Graphviz overview with only the main biological and reporting stages.

![Pipeline overview](docs/pipeline_overview.svg)

Render it with Graphviz:

```bash
dot -Tsvg docs/pipeline_overview.dot -o docs/pipeline_overview.svg
dot -Tpdf docs/pipeline_overview.dot -o docs/pipeline_overview.pdf
dot -Tpng docs/pipeline_overview.dot -o docs/pipeline_overview.png
```

## Important Output Cleanup

Use `--keep-important true` to prune each sample directory after a successful run. The cleanup keeps the final annotated CSV, final merged VCF, normalized caller VCFs (Mutect2, VarDict, LoFreq) and indexes, RG BAMs and indexes, Mutect bamouts and their indexes, `stats/`, `cnvkit/`, and `stout_sterr/`.

## Containers

Container images are pinned in `conf/containers.config` by digest, without a `docker://` prefix. Docker needs the plain name; Singularity and Apptainer get the prefix added by Nextflow. Custom images are expected to be pulled from Docker Hub by digest; Docker build contexts and original tool sources are intentionally not included in this repository.

This directory contains small helper scripts that are part of the Nextflow
pipeline itself.

- `gencore_multiqc_custom.py`: builds MultiQC custom-content files from GenCore
  JSON reports and links to Nextflow execution reports.
- `merge_caller_vcfs.py`: merges the normalised Mutect2, VarDict and LoFreq VCFs
  of both UMI modes into one VCF with a complete header. It replaces the
  container's `Merge2Vcfs.py` and only needs the Python standard library, so it
  runs inside the `python_custom` image. Tests live in `../tests/`.
- `mark_sv_artifacts.py`: marks Manta SVs found in a given fraction of the
  batch, the SV counterpart of the container's `Mark_artifacts_1.3.1.py`.
  It also needs only the Python standard library.

The other custom analysis scripts (artifact marking, add_dpaf, stats) are
baked into the pinned `python_custom` container and are intentionally not
tracked in this repository.

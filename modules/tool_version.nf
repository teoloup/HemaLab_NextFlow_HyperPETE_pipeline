process TOOL_VERSION {
  tag "$tool"
  label 'small'

  // Dynamic container: each tool is probed inside its own pinned image.
  // No `withLabel` container mapping applies here, so this is the only source.
  container { image }

  input:
  tuple val(tool), val(image), val(version_cmd)

  output:
  path "versions/${tool}.txt", emit: version

  script:
  """
  mkdir -p versions
  # Never fail the run over a missing/odd --version implementation; the pinned
  # digest below is the authoritative provenance regardless of the version text.
  { ${version_cmd} ; } > versions/raw.txt 2>&1 || true
  {
    printf 'TOOL\\t%s\\n' "${tool}"
    printf 'IMAGE\\t%s\\n' "${image}"
    echo "RAW_BEGIN"
    cat versions/raw.txt
    echo "RAW_END"
  } > versions/${tool}.txt
  """
}

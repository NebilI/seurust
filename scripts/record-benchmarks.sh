#!/usr/bin/env bash
# Run scripts/bench-all-kernels.R in both timing and error modes, capture
# machine and package metadata, and write benchmarks/v<version>.md.
#
# Usage:
#   scripts/record-benchmarks.sh [version]
#
# If version is omitted, reads Version from seurust/DESCRIPTION.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
desc="$root/seurust/DESCRIPTION"
bench_script="$root/scripts/bench-all-kernels.R"
out_dir="$root/benchmarks"

version="${1:-$(awk '/^Version:[[:space:]]*/ { print $2; exit }' "$desc")}"
if [[ -z "$version" ]]; then
  echo "Error: could not determine seurust version" >&2
  exit 1
fi
version="${version#v}"

mkdir -p "$out_dir"
out_file="$out_dir/v${version}.md"
commit_sha="$(git -C "$root" rev-parse --short HEAD)"
run_date="$(date -u +%Y-%m-%d)"

meta_json="$(Rscript --vanilla -e '
  .libPaths(c(
    Sys.getenv("SEURUST_LIB", unset = "/tmp/lib-seurust"),
    Sys.getenv("R_LIBS_USER", unset = path.expand("~/R/library")),
    .libPaths()
  ))
  pv <- function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "unknown")
  nthreads <- max(1L, as.integer(parallel::detectCores()) - 1L)
  if (requireNamespace("Seurat", quietly = TRUE) && exists("getThreads", envir = asNamespace("Seurat"), inherits = FALSE)) {
    nthreads <- as.integer(Seurat::getThreads(verbose = FALSE))
  }
  cat(sprintf(
    "R_VER=%s\nSEURAT_VER=%s\nSEURATOBJECT_VER=%s\nMATRIX_VER=%s\nMICROBENCH_VER=%s\nSEURUST_VER=%s\nNTHREADS=%d\n",
    paste0(R.version$major, ".", R.version$minor),
    pv("Seurat"), pv("SeuratObject"), pv("Matrix"), pv("microbenchmark"), pv("seurust"),
    nthreads
  ))
')"

eval "$meta_json"
rustc_ver="$(rustc --version 2>/dev/null || echo 'unknown')"
os_info="$(uname -srm)"

echo "Running timing benchmarks for seurust ${version} against Seurat ${SEURAT_VER}..." >&2
timing_table="$(Rscript "$bench_script" | grep '^|')"

echo "Running numeric error checks..." >&2
error_table="$(SEURUST_BENCH_MODE=error Rscript "$bench_script" | grep '^|')"

cat >"$out_file" <<EOF
# seurust ${version} Benchmarks (Seurat ${SEURAT_VER})

- **Date:** ${run_date}
- **seurust:** ${version} (commit \`${commit_sha}\`)
- **Seurat:** ${SEURAT_VER} (SeuratObject ${SEURATOBJECT_VER}, Matrix ${MATRIX_VER})
- **Threads:** \`setThreads(${NTHREADS})\`

## Kernel Timings vs Seurat (C++)

Speedup = Seurat time ÷ seurust time. Values above 1.0× mean seurust is faster.

${timing_table}

## Numeric Error vs Seurat (C++)

${error_table}

## Machine

| | |
| --- | --- |
| OS | ${os_info} |
| R | ${R_VER} |
| Seurat | ${SEURAT_VER} |
| SeuratObject | ${SEURATOBJECT_VER} |
| Matrix | ${MATRIX_VER} |
| microbenchmark | ${MICROBENCH_VER} |
| seurust | ${version} (\`${commit_sha}\`) |
| Rust | ${rustc_ver} |
EOF

echo "Wrote ${out_file}"
echo "Next: add v${version}.md to benchmarks/README.md and refresh README.md."

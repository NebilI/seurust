#!/usr/bin/env bash
# Check whether upstream satijalab/seurat has a newer release with native C++/R
# kernel changes compared to the Seurat version currently targeted by seurust.
#
# Usage:
#   scripts/check-seurat-upstream.sh
#   scripts/check-seurat-upstream.sh --from v5.6.0
#   scripts/check-seurat-upstream.sh --exit-code   # exits 2 when UPDATE_NEEDED
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
desc="$root/seurust/DESCRIPTION"

from_tag=""
use_exit_code=0

usage() {
  echo "Usage: $0 [--from <tag>] [--exit-code]" >&2
  echo "  --from <tag>  Override current Seurat target tag (default: parsed from seurust/DESCRIPTION)" >&2
  echo "  --exit-code   Exit with code 2 if upstream has native changes requiring a sync" >&2
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --from)
      from_tag="${2:-}"
      shift 2
      ;;
    --exit-code)
      use_exit_code=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      usage
      exit 1
      ;;
  esac
done

if ! command -v gh >/dev/null 2>&1; then
  echo "Error: gh CLI is required to query satijalab/seurat." >&2
  exit 1
fi

if [[ -z "$from_tag" ]]; then
  # Parse 'Seurat' (>= X.Y.Z) or Seurat (>= X.Y.Z) from seurust/DESCRIPTION
  current_ver="$(sed -n "s/.*'*Seurat'*[[:space:]]*(>=[[:space:]]*\([0-9][0-9.]*\)).*/\1/p" "$desc" | head -n 1)"
  if [[ -z "$current_ver" ]]; then
    echo "Error: could not parse target Seurat version from $desc" >&2
    exit 1
  fi
  from_tag="v${current_ver}"
fi

latest_tag="$(gh api repos/satijalab/seurat/releases/latest --jq '.tag_name' 2>/dev/null || true)"
if [[ -z "$latest_tag" ]]; then
  latest_tag="$(gh api repos/satijalab/seurat/tags --jq '.[0].name')"
fi

echo "Current seurust target: ${from_tag}"
echo "Latest upstream Seurat: ${latest_tag}"

if [[ "$from_tag" == "$latest_tag" ]]; then
  echo "STATUS=UP_TO_DATE"
  exit 0
fi

compare_json="$(gh api "repos/satijalab/seurat/compare/${from_tag}...${latest_tag}")"

native_files="$(printf '%s' "$compare_json" | jq -r '
  .files[]
  | select(.filename | startswith("src/") or . == "R/RcppExports.R")
  | "\(.status)\t+\(.additions)/-\(.deletions)\t\(.filename)"
')"

rcpp_patch="$(printf '%s' "$compare_json" | jq -r '
  .files[]
  | select(.filename == "R/RcppExports.R")
  | .patch // ""
')"

added_exports="$(printf '%s\n' "$rcpp_patch" | sed -n 's/^+\([A-Za-z0-9_.][A-Za-z0-9_.]*\)[[:space:]]*<-[[:space:]]*function(.*/\1/p' | sort -u)"
removed_exports="$(printf '%s\n' "$rcpp_patch" | sed -n 's/^-\([A-Za-z0-9_.][A-Za-z0-9_.]*\)[[:space:]]*<-[[:space:]]*function(.*/\1/p' | sort -u)"

# Native Seurat C++ exports intentionally NOT ported to seurust (e.g., C++ ABI
# bridges to external on-disk libraries like Annoy or BPCells MatrixLoader).
UNPORTED_EXPORTS=(
  "AnnoySearchCpp"
  "cppls_cpp"
  "kernelpls_cpp"
)

is_unported() {
  local fn="$1"
  for u in "${UNPORTED_EXPORTS[@]}"; do
    if [[ "$fn" == "$u" ]]; then
      return 0
    fi
  done
  return 1
}

echo
echo "=== Native file changes (${from_tag}...${latest_tag}) ==="
if [[ -z "$native_files" ]]; then
  echo "(none)"
  echo
  echo "STATUS=NO_NATIVE_CHANGES"
  exit 0
fi

printf '%s\n' "$native_files"

portable_added=""
ignored_added=""
while IFS= read -r fn; do
  [[ -z "$fn" ]] && continue
  if is_unported "$fn"; then
    ignored_added+="${fn}"$'\n'
  else
    portable_added+="${fn}"$'\n'
  fi
done <<< "$added_exports"

portable_removed=""
while IFS= read -r fn; do
  [[ -z "$fn" ]] && continue
  if ! is_unported "$fn"; then
    portable_removed+="${fn}"$'\n'
  fi
done <<< "$removed_exports"

echo
echo "=== R/RcppExports.R added functions (portable) ==="
if [[ -n "$portable_added" ]]; then
  printf '%s' "$portable_added"
else
  echo "(none)"
fi

if [[ -n "$ignored_added" ]]; then
  echo
  echo "=== R/RcppExports.R added functions (intentionally unported ABI bridges) ==="
  printf '%s' "$ignored_added"
fi

echo
echo "=== R/RcppExports.R removed/signature-changed functions ==="
if [[ -n "$portable_removed" ]]; then
  printf '%s' "$portable_removed"
else
  echo "(none)"
fi

# Check whether any existing non-PLS/non-Annoy C++ source files changed
other_native_files="$(printf '%s\n' "$native_files" | grep -Ev '(R/RcppExports\.R|src/RcppExports\.cpp|src/Makevars(\.win)?|src/pls.*|src/annoy_nn\.cpp)$' || true)"

echo
if [[ -z "$portable_added" && -z "$portable_removed" && -z "$other_native_files" ]]; then
  echo "STATUS=NO_PORTABLE_NATIVE_CHANGES"
  exit 0
fi

echo "STATUS=UPDATE_NEEDED"
if [[ "$use_exit_code" -eq 1 ]]; then
  exit 2
fi

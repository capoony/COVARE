#!/usr/bin/env bash
# ==============================================================================
# 09_figures.sh
#
# Stage 09: Figure generation. Wraps R/run_figures.R.

#
# Arguments:
#   --config <file>   Path to pipeline_config.yaml (required)
#
# Exit codes: 0 success, non-zero on failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

CONFIG=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="$2"; shift 2 ;;
    *) die "Unknown argument: $1" ;;
  esac
done
[[ -z "$CONFIG" ]] && die "Usage: $0 --config <pipeline_config.yaml>"
[[ -f "$CONFIG" ]] || die "Config file not found: $CONFIG"

check_cmd Rscript
log_info "Running figure generation ..."
# Force data.table (and any other OpenMP-based library) to a small, fixed
# number of threads. On high-core-count machines, data.table's internal
# OpenMP parallelism has been observed to trigger a "realloc(): invalid
# pointer" segfault when processing very large tables (e.g. the multi-
# hundred-MB SNP-wise/PCA-window result tables read in this stage). This
# mirrors the OMP_NUM_THREADS=1 workaround already used elsewhere in this
# project family for the same class of issue.
OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" Rscript "${SCRIPT_DIR}/../R/run_figures.R" --config "$CONFIG"

log_info "Figure generation stage finished successfully."
exit 0

#!/usr/bin/env bash
# ==============================================================================
# 08_permutations.sh
#
# Stage: Permutation tests (OPTIONAL; controlled by permutation.enabled in
# the config). Wraps R/run_permutations.R. Writes to results/07_permutations/.
#
# This stage reruns the full local PCA + PC-model workflow for every
# permutation and can be slow; it is skipped automatically by the R script
# when permutation.enabled is false.
#
# Arguments:
#   --config <file>   Path to pipeline_config.yaml (required)
#
# Exit codes: 0 success (including "skipped"), non-zero on failure.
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
log_info "Running permutation tests (optional stage) ..."
Rscript "${SCRIPT_DIR}/../R/run_permutations.R" --config "$CONFIG"
log_info "Permutation stage finished."
exit 0

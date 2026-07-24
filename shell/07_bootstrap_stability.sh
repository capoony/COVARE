#!/usr/bin/env bash
# ==============================================================================
# 07_bootstrap_stability.sh
#
# Stage 07: PCA stability / SNP-bootstrap analysis (OPTIONAL; controlled by
# bootstrap.enabled in the config). Wraps R/run_bootstrap_stability.R.
#
# This stage can be computationally intensive and is skipped automatically
# by the R script itself when bootstrap.enabled is false.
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
log_info "Running bootstrap / stability analysis (optional stage) ..."
Rscript "${SCRIPT_DIR}/../R/run_bootstrap_stability.R" --config "$CONFIG"
log_info "Bootstrap / stability stage finished."
exit 0

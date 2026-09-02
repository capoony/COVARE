#!/usr/bin/env bash
# ==============================================================================
# 08_candidate_regions.sh
#
# Stage 08: Candidate region integration. Wraps R/run_candidate_regions.R.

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
log_info "Running candidate-region integration ..."
Rscript "${SCRIPT_DIR}/../R/run_candidate_regions.R" --config "$CONFIG"
log_info "Candidate region integration stage finished successfully."
exit 0

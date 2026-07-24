#!/usr/bin/env bash
# ==============================================================================
# 01_validate_input.sh
#
# Stage 01: Input validation and preprocessing. Wraps R/run_validate_input.R.
#
# Arguments:
#   --config <file>   Path to pipeline_config.yaml (required)
#
# Exit codes: 0 success, 1 validation failure / malformed input.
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
log_info "Running input validation ..."
Rscript "${SCRIPT_DIR}/../R/run_validate_input.R" --config "$CONFIG"
log_info "Input validation stage finished successfully."
exit 0

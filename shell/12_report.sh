#!/usr/bin/env bash
# ==============================================================================
# 12_report.sh
#
# Stage 12: Final summary report generation. Wraps R/render_report.R, which
# renders R/run_report.Rmd to HTML using rmarkdown.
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
log_info "Rendering final summary report ..."
Rscript "${SCRIPT_DIR}/../R/render_report.R" --config "$CONFIG"
log_info "Report stage finished successfully."
exit 0

#!/usr/bin/env bash
# ==============================================================================
# 00_check_dependencies.sh
#
# Checks/installs R package dependencies required by the HaplotypePCA
# pipeline and records software versions to the logs directory.
#
# Arguments:
#   --log-dir <dir>    Directory to write the dependency manifest to (required)
#   --install          Attempt to automatically install missing packages
#   --no-install       Fail immediately if packages are missing (no install attempt)
#
# Exit codes: 0 success, 1 missing dependencies / installation failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

LOG_DIR=""
INSTALL_FLAG=""
NO_INSTALL_FLAG=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --log-dir) LOG_DIR="$2"; shift 2 ;;
    --install) INSTALL_FLAG="--install"; shift ;;
    --no-install) NO_INSTALL_FLAG="--no-install"; shift ;;
    *) die "Unknown argument: $1" ;;
  esac
done

[[ -z "$LOG_DIR" ]] && die "Usage: $0 --log-dir <dir> [--install|--no-install]"

check_cmd Rscript
mkdir -p "$LOG_DIR"

log_info "Checking R package dependencies ..."
if ! Rscript "${SCRIPT_DIR}/../R/check_dependencies.R" --log-dir "$LOG_DIR" $INSTALL_FLAG $NO_INSTALL_FLAG; then
  die "Dependency check failed."
fi

log_info "Dependency check passed."
exit 0

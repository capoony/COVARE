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

# ------------------------------------------------------------------------------
# Serialize concurrent dependency checks/installs.
#
# When multiple datasets/configs are run concurrently (e.g. via
# shell/run_all_datasets.sh launching several shell/main.sh invocations in
# parallel, or independent background jobs), each would otherwise call this
# stage at roughly the same time. If package installation is enabled
# (--install-deps), simultaneous install.packages()/BiocManager::install()
# calls against the SAME shared R library path can corrupt the library (e.g.
# partially-written package directories, "cannot remove prior installation"
# errors) since install.packages() is not safe to run concurrently against
# one library location. A single flock-based lock file (shared across all
# pipeline runs, independent of --log-dir which differs per dataset) ensures
# only one dependency check/install runs at a time; concurrent invocations
# simply wait their turn rather than racing.
# ------------------------------------------------------------------------------
LOCK_FILE="/tmp/.haplotypepca_check_dependencies.lock"

log_info "Checking R package dependencies ..."
{
  flock -w 600 200 || die "Timed out waiting for dependency-check lock ($LOCK_FILE); another run may be stuck."
  Rscript "${SCRIPT_DIR}/../R/check_dependencies.R" --log-dir "$LOG_DIR" $INSTALL_FLAG $NO_INSTALL_FLAG
} 200>"$LOCK_FILE" || die "Dependency check failed."

log_info "Dependency check passed."
exit 0


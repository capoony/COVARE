#!/usr/bin/env bash
# ==============================================================================
# make_test_data.sh
#
# Generates the synthetic end-to-end test dataset for the HaplotypePCA
# pipeline by wrapping R/make_synthetic_dataset.R.
#
# Arguments:
#   --outdir <dir>   Output directory [default: test/data]
#   --seed <int>     Random seed [default: 42]
#
# Exit codes: 0 success, non-zero on failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

OUTDIR="test/data"
SEED="42"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir) OUTDIR="$2"; shift 2 ;;
    --seed) SEED="$2"; shift 2 ;;
    *) die "Unknown argument: $1" ;;
  esac
done

check_cmd Rscript
log_info "Generating synthetic test dataset in ${OUTDIR} (seed=${SEED}) ..."
Rscript "${SCRIPT_DIR}/../R/make_synthetic_dataset.R" --outdir "$OUTDIR" --seed "$SEED"
log_info "Synthetic test dataset generated successfully."
exit 0

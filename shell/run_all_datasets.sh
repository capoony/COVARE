#!/usr/bin/env bash
# ==============================================================================
# run_all_datasets.sh
#
# Master convenience script that runs the full HaplotypePCA pipeline
# (shell/main.sh) end-to-end on all three bundled datasets, in sequence:
#
#   1. Synthetic end-to-end test dataset (generated on the fly by
#      shell/make_test_data.sh)                  -> test/config/test_config.yaml
#   2. Barghi et al. (2017) Drosophila E&R data   -> config/pipeline_config.yaml
#   3. Martins et al. (2014) infection-selection
#      E&R data                                  -> config/martins_2014_config.yaml
#
# Each dataset writes to its own independent output_dir (test/results,
# results, results_Martins2014 respectively; see the corresponding config
# files), so all three can be run back-to-back without clobbering each
# other's outputs. Each stage is restartable (see shell/main.sh / README.md),
# so re-running this script after a partial failure will resume rather than
# recompute already-completed stages, unless --force is passed through.
#
# Usage:
#   shell/run_all_datasets.sh [options]
#
# Options (all optional; forwarded verbatim to every shell/main.sh call):
#   --install-deps          Allow stage 00 to automatically install missing
#                            R packages (recommended for a first run)
#   --no-install-deps       Fail immediately if packages are missing
#   --force                 Force re-execution of all stages for all datasets
#   --dry-run               Print the planned commands without executing them
#   --threads <N>           Override compute.threads for all three runs
#   --skip-test             Skip the synthetic test dataset run
#   --skip-barghi           Skip the Barghi_2017 run
#   --skip-martins          Skip the Martins_2014 run
#   -h, --help              Show this help message and exit
#
# Exit codes: 0 success, 1 usage error, >1 if any dataset run fails.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

usage() {
  sed -n '2,36p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

EXTRA_ARGS=()
SKIP_TEST="truf"
SKIP_BARGHI="true"
SKIP_MARTINS="false"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --install-deps) EXTRA_ARGS+=(--install-deps); shift ;;
    --no-install-deps) EXTRA_ARGS+=(--no-install-deps); shift ;;
    --force) EXTRA_ARGS+=(--force); shift ;;
    --dry-run) EXTRA_ARGS+=(--dry-run); shift ;;
    --threads) EXTRA_ARGS+=(--threads "$2"); shift 2 ;;
    --skip-test) SKIP_TEST="true"; shift ;;
    --skip-barghi) SKIP_BARGHI="true"; shift ;;
    --skip-martins) SKIP_MARTINS="true"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $1 (use --help for usage)" ;;
  esac
done

cd "$PROJECT_ROOT"

log_info "=============================================================="
log_info " HaplotypePCA :: run_all_datasets.sh"
log_info " Project root: $PROJECT_ROOT"
log_info "=============================================================="

# ------------------------------------------------------------------------------
# 1. Synthetic end-to-end test dataset
# ------------------------------------------------------------------------------
if [[ "$SKIP_TEST" == "false" ]]; then
  log_info "--------------------------------------------------------------"
  log_info "[1/3] Synthetic test dataset"
  log_info "--------------------------------------------------------------"
  if [[ ! -f "test/data/allele_frequencies.tsv" ]]; then
    log_info "Test data not found; generating via shell/make_test_data.sh ..."
    bash shell/make_test_data.sh --outdir test/data --seed 42
  else
    log_info "Test data already present in test/data/; skipping generation."
  fi
  bash shell/main.sh --config test/config/test_config.yaml "${EXTRA_ARGS[@]}"
  log_info "[1/3] Synthetic test dataset pipeline complete."
else
  log_info "[1/3] Synthetic test dataset run skipped (--skip-test)."
fi

# ------------------------------------------------------------------------------
# 2. Barghi et al. (2017) Drosophila E&R dataset
# ------------------------------------------------------------------------------
if [[ "$SKIP_BARGHI" == "false" ]]; then
  log_info "--------------------------------------------------------------"
  log_info "[2/3] Barghi et al. (2017) dataset"
  log_info "--------------------------------------------------------------"
  bash shell/main.sh --config config/pipeline_config.yaml "${EXTRA_ARGS[@]}"
  log_info "[2/3] Barghi_2017 pipeline complete."
else
  log_info "[2/3] Barghi_2017 run skipped (--skip-barghi)."
fi

# ------------------------------------------------------------------------------
# 3. Martins et al. (2014) infection-selection E&R dataset
# ------------------------------------------------------------------------------
if [[ "$SKIP_MARTINS" == "false" ]]; then
  log_info "--------------------------------------------------------------"
  log_info "[3/3] Martins et al. (2014) dataset"
  log_info "--------------------------------------------------------------"
  bash shell/main.sh --config config/martins_2014_config.yaml "${EXTRA_ARGS[@]}"
  log_info "[3/3] Martins_2014 pipeline complete."
else
  log_info "[3/3] Martins_2014 run skipped (--skip-martins)."
fi

log_info "=============================================================="
log_info " All requested dataset pipelines completed successfully."
log_info " Reports:"
[[ "$SKIP_TEST" == "false" ]] && log_info "   test/results/11_reports/pipeline_summary_report.html"
[[ "$SKIP_BARGHI" == "false" ]] && log_info "   results/11_reports/pipeline_summary_report.html"
[[ "$SKIP_MARTINS" == "false" ]] && log_info "   results_Martins2014/11_reports/pipeline_summary_report.html"
log_info "=============================================================="
exit 0

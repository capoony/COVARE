#!/usr/bin/env bash
# ==============================================================================
# run_all_datasets.sh
#
# Master convenience script that runs the full HaplotypePCA pipeline
# (shell/main.sh) on all four bundled empirical datasets, in sequence:
#
#   0. PRELIMINARY  Prepare Pristionchus 2025 data
#                    shell/EmpiricalAnalyses/PreparePristionchus.sh
#                    (downloads raw .sync files and builds AF/weights matrices;
#                    skips automatically if the processed data already exist)
#   1. Barghi et al. (2017) Drosophila E&R   -> barghi_2017_config.yaml
#   2. Martins et al. (2014) infection E&R   -> martins_2014_config.yaml
#   3. Pristionchus 2025 E&R                  -> pristionchus_2025_config.yaml
#   4. Tobler et al. (2014) Drosophila E&R   -> tobler_2014_config.yaml
#   5. Recombination-rate correlation (D_mel) -> shell/11_recombination_correlation.sh
#
# All results and configs live under results/EmiricalAnalyses/:
#   config dir   : results/EmiricalAnalyses/config/
#   result dirs  : results/EmiricalAnalyses/<dataset>/ (or results_<dataset>/)
# Each pipeline step writes to its own independent output_dir (see the
# corresponding config), so steps can be run back-to-back without clobbering
# one another. Every stage is restartable (see shell/main.sh / README.md), so
# re-running this script after a partial failure resumes rather than recomputes
# already-completed stages, unless --force is passed through.
#
# Usage:
#   shell/EmpiricalAnalyses/run_all_datasets.sh [options]
#
# Options (all optional; pipeline options are forwarded to every shell/main.sh
# call):
#   --install-deps            Allow stage 00 to automatically install missing
#                              R packages (recommended for a first run)
#   --no-install-deps         Fail immediately if packages are missing
#   --force                   Force re-execution of all stages for all datasets
#   --dry-run                 Print the planned commands without executing them
#   --threads <N>             Override compute.threads for all pipeline runs
#   --only <step>             Run only the given step (0-5), then exit
#   --skip-prepare            Skip the Pristionchus data-preparation step
#   --skip-barghi             Skip the Barghi_2017 run
#   --skip-martins            Skip the Martins_2014 run
#   --skip-pristionchus       Skip the Pristionchus_2025 run
#   --skip-tobler             Skip the Tobler_2014 run
#   --skip-recomb             Skip the recombination-correlation step
#   -h, --help                Show this help message and exit
#
# Exit codes: 0 success, 1 usage error, >1 if any step fails.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
source "${PROJECT_ROOT}/shell/lib_common.sh"

RESULTS_ROOT="${PROJECT_ROOT}/results/EmiricalAnalyses"
CONFIG_DIR="${RESULTS_ROOT}/config"

usage() {
  sed -n "2,41p" "${BASH_SOURCE[0]}" | sed "s/^# \\{0,1\\}//"
}

EXTRA_ARGS=()
ONLY_STEP=""
SKIP_PREPARE="false"
SKIP_BARGHI="false"
SKIP_MARTINS="false"
SKIP_PRISTIONCHUS="false"
SKIP_TOBLER="false"
SKIP_RECOMB="false"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --install-deps) EXTRA_ARGS+=(--install-deps); shift ;;
    --no-install-deps) EXTRA_ARGS+=(--no-install-deps); shift ;;
    --force) EXTRA_ARGS+=(--force); shift ;;
    --dry-run) EXTRA_ARGS+=(--dry-run); shift ;;
    --threads) EXTRA_ARGS+=(--threads "$2"); shift 2 ;;
    --only) ONLY_STEP="$2"; shift 2 ;;
    --skip-prepare) SKIP_PREPARE="true"; shift ;;
    --skip-barghi) SKIP_BARGHI="true"; shift ;;
    --skip-martins) SKIP_MARTINS="true"; shift ;;
    --skip-pristionchus) SKIP_PRISTIONCHUS="true"; shift ;;
    --skip-tobler) SKIP_TOBLER="true"; shift ;;
    --skip-recomb) SKIP_RECOMB="true"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $1 (use --help for usage)" ;;
  esac
done

cd "$PROJECT_ROOT"

log_info "=============================================================="
log_info " HaplotypePCA :: run_all_datasets.sh"
log_info " Project root: $PROJECT_ROOT"
log_info " Results root: $RESULTS_ROOT"
log_info " Config dir:   $CONFIG_DIR"
log_info "=============================================================="

mkdir -p "$RESULTS_ROOT"
[[ -d "$CONFIG_DIR" ]] || die "Config directory not found: $CONFIG_DIR"

# should_run <step_number> <skip_flag>
# Returns 0 (run) unless the step was skipped via --skip-* or --only selects
# a different step.
should_run() {
  local num="$1" skip="$2"
  [[ "$skip" == "false" ]] || return 1
  [[ -z "$ONLY_STEP" || "$ONLY_STEP" == "$num" ]] || return 1
  return 0
}

run_pipeline() {
  local label="$1" config="$2"
  log_info "--------------------------------------------------------------"
  log_info "[$label] Running HaplotypePCA pipeline"
  log_info "  Config: $config"
  log_info "--------------------------------------------------------------"
  bash "${PROJECT_ROOT}/shell/main.sh" --config "$config" "${EXTRA_ARGS[@]}"
  log_info "[$label] pipeline complete."
}

# ------------------------------------------------------------------------------
# STEP 0 -- Prepare Pristionchus 2025 data (preliminary)
# ------------------------------------------------------------------------------
if should_run 0 "$SKIP_PREPARE"; then
  log_info "--------------------------------------------------------------"
  log_info "[0/5] Preparing Pristionchus 2025 data"
  log_info "--------------------------------------------------------------"
  bash "${SCRIPT_DIR}/PreparePristionchus.sh"
  log_info "[0/5] Pristionchus data preparation complete."
fi
# ------------------------------------------------------------------------------
# STEP 1 -- Barghi et al. (2017) Drosophila E&R dataset
# ------------------------------------------------------------------------------
if should_run 1 "$SKIP_BARGHI"; then
  log_info "--------------------------------------------------------------"
  log_info "[1/5] Barghi et al. (2017) dataset"
  log_info "--------------------------------------------------------------"
  run_pipeline "Barghi_2017" "${CONFIG_DIR}/barghi_2017_config.yaml"
  log_info "[1/5] Barghi_2017 pipeline complete."
fi

# ------------------------------------------------------------------------------
# STEP 2 -- Martins et al. (2014) infection-selection E&R dataset
# ------------------------------------------------------------------------------
if should_run 2 "$SKIP_MARTINS"; then
  log_info "--------------------------------------------------------------"
  log_info "[2/5] Martins et al. (2014) dataset"
  log_info "--------------------------------------------------------------"
  run_pipeline "Martins_2014" "${CONFIG_DIR}/martins_2014_config.yaml"
  log_info "[2/5] Martins_2014 pipeline complete."
fi

# ------------------------------------------------------------------------------
# STEP 3 -- Pristionchus 2025 experimental-evolution dataset
# ------------------------------------------------------------------------------
if should_run 3 "$SKIP_PRISTIONCHUS"; then
  log_info "--------------------------------------------------------------"
  log_info "[3/5] Pristionchus 2025 dataset"
  log_info "--------------------------------------------------------------"
  run_pipeline "Pristionchus_2025" "${CONFIG_DIR}/pristionchus_2025_config.yaml"
  log_info "[3/5] Pristionchus_2025 pipeline complete."
fi

# ------------------------------------------------------------------------------
# STEP 4 -- Tobler et al. (2014) Drosophila E&R dataset
# ------------------------------------------------------------------------------
if should_run 4 "$SKIP_TOBLER"; then
  log_info "--------------------------------------------------------------"
  log_info "[4/5] Tobler et al. (2014) dataset"
  log_info "--------------------------------------------------------------"
  run_pipeline "Tobler_2014" "${CONFIG_DIR}/tobler_2014_config.yaml"
  log_info "[4/5] Tobler_2014 pipeline complete."
fi

# ------------------------------------------------------------------------------
# STEP 5 -- Recombination-rate correlation (D. melanogaster only)
# ------------------------------------------------------------------------------
if should_run 5 "$SKIP_RECOMB"; then
  log_info "--------------------------------------------------------------"
  log_info "[5/5] Recombination-rate correlation (D. melanogaster)"
  log_info "--------------------------------------------------------------"
  bash "${PROJECT_ROOT}/shell/EmpiricalAnalyses/shell/recombination_correlation.sh" \
    --outdir "${RESULTS_ROOT}/recombination_correlation" \
    --datasets "Martins2014=${RESULTS_ROOT}/results_Martins2014,Tobler2014=${RESULTS_ROOT}/results_Tobler2014"
  log_info "[5/5] Recombination-correlation step complete."
fi

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
log_info "=============================================================="
log_info " All requested dataset pipelines completed successfully."
log_info " Reports:"
[[ "$SKIP_BARGHI" == "false" ]] && log_info "   Barghi_2017:     ${RESULTS_ROOT}/results_Barghi2017/09_reports/pipeline_summary_report.html"
[[ "$SKIP_MARTINS" == "false" ]] && log_info "   Martins_2014:    ${RESULTS_ROOT}/results_Martins2014/09_reports/pipeline_summary_report.html"
[[ "$SKIP_PRISTIONCHUS" == "false" ]] && log_info "   Pristionchus_2025: ${RESULTS_ROOT}/pristionchus_2025/09_reports/pipeline_summary_report.html"
[[ "$SKIP_TOBLER" == "false" ]] && log_info "   Tobler_2014:     ${RESULTS_ROOT}/results_Tobler2014/09_reports/pipeline_summary_report.html"
[[ "$SKIP_RECOMB" == "false" ]] && log_info "   Recombination:   ${RESULTS_ROOT}/recombination_correlation/recombination_correlation_report.md"
log_info "=============================================================="
exit 0

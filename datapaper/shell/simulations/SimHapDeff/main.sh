#!/usr/bin/env bash
# ==============================================================================
# main.sh  --  COVARE SLiM validation pipeline (SimHapDeff)
#
# Full three-stage orchestrator for the compact haplotype-validation analysis:
#
#   STAGE 1  SLiM simulations
#            Run forward SLiM simulations for all conditions (K=1,2,4,8;
#            4 (s,r,af) combinations = 16 conditions, 200 evolutionary runs
#            total plus 2 burn-ins) and build COVARE-compatible input
#            files (AF matrices + metadata).
#            Script: run_compact_haplotype_validation.sh
#            Output: datapaper/results/simulations/SimHapDeff/COVARE_input/
#
#   STAGE 2  COVARE
#            Submit a PBS job array (one task per condition, 64 CPUs each)
#            that runs the repository's shell/main.sh through the full COVARE pipeline
#            (stages 00-10) for every condition.  Waits for all PBS tasks to
#            finish before proceeding.
#            Script: submit_simexphap_pbs.sh / pbs_run_simexphap.sh
#            Output: datapaper/results/simulations/SimHapDeff/COVARE_results/<condition>/
#
#   STAGE 3  D_eff validation analysis
#            Join COVARE windows_pca_summary.tsv results to simulation
#            ground truth (*.truth.tsv) and produce calibration tables and
#            publication figures.
#            Script: analyze_deff_validation.R
#            Output: datapaper/results/simulations/SimHapDeff/deff_validation/
#
# Usage:
#   bash datapaper/shell/simulations/SimHapDeff/main.sh [--from-stage N] [--skip-pbs-wait]
#                                         [--array-throttle N] [--dry-run]
#
# Options:
#   --from-stage N      Start from stage N (1, 2, or 3) [default: 1]
#   --skip-pbs-wait     Submit PBS array and return immediately without
#                       waiting for all tasks to finish (stage 3 must then
#                       be run manually after the array completes)
#   --array-throttle N  Max concurrently running PBS tasks [default: 3]
#   --dry-run           Print commands without executing them
#   -h, --help          Show this help
#
# The core pipeline lives in the repository one level above datapaper/;
# paths are derived from this script's location, so it can be invoked from
# any working directory:
#   bash datapaper/shell/simulations/SimHapDeff/main.sh
# ==============================================================================
set -euo pipefail

# ------------------------------------------------------------------------------
# Paths (derived from this script's location → portable)
# ------------------------------------------------------------------------------
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
SCRIPT_DIR="${PROJECT_ROOT}/shell/simulations/SimHapDeff"
SIMDIR="${PROJECT_ROOT}/results/simulations/SimHapDeff"
INPUT_DIR="${SIMDIR}/COVARE_input"
RESULTS_DIR="${SIMDIR}/COVARE_results"
LOG_DIR="${SIMDIR}/logs"
VALIDATION_OUTDIR="${SIMDIR}/deff_validation"
MANIFEST="${SIMDIR}/run_manifest.csv"

# ------------------------------------------------------------------------------
# Defaults
# ------------------------------------------------------------------------------
FROM_STAGE=1
SKIP_PBS_WAIT="false"
ARRAY_THROTTLE=3
DRY_RUN="false"

# ------------------------------------------------------------------------------
# Argument parsing
# ------------------------------------------------------------------------------
while [[ $# -gt 0 ]]; do
  case "$1" in
    --from-stage)     FROM_STAGE="$2";       shift 2 ;;
    --skip-pbs-wait)  SKIP_PBS_WAIT="true";  shift   ;;
    --array-throttle) ARRAY_THROTTLE="$2";   shift 2 ;;
    --dry-run)        DRY_RUN="true";        shift   ;;
    -h|--help)
      sed -n '2,48p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "Unknown argument: $1  (use --help)" >&2; exit 1 ;;
  esac
done

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
run() {
  if [[ "${DRY_RUN}" == "true" ]]; then
    echo "[DRY-RUN] $*"
  else
    eval "$@"
  fi
}

echo "=============================================================="
echo " COVARE SLiM validation pipeline"
echo " Project root:   ${PROJECT_ROOT}"
echo " Starting stage: ${FROM_STAGE}"
echo " Dry-run:        ${DRY_RUN}"
echo "=============================================================="
mkdir -p "${LOG_DIR}/pbs" "${RESULTS_DIR}" "${VALIDATION_OUTDIR}"

# ==============================================================================
# STAGE 1 -- SLiM simulations + build COVARE inputs
# ==============================================================================
if [[ "${FROM_STAGE}" -le 1 ]]; then
  log "=== STAGE 1: SLiM simulations ==="

  N_AF=$(ls -A "${INPUT_DIR}"/*.AF.tsv 2>/dev/null | wc -l || true)
  if [[ "${N_AF}" -ge 16 ]]; then
    log "  COVARE inputs already present (${N_AF} AF files) -- skipping SLiM."
    log "  Delete ${INPUT_DIR} and re-run with --from-stage 1 to force re-simulation."
  else
    log "  Running: run_compact_haplotype_validation.sh -> ${SIMDIR}"
    run bash "${SCRIPT_DIR}/run_compact_haplotype_validation.sh" "${SIMDIR}"
    log "  Stage 1 complete. Inputs written to ${INPUT_DIR}"
  fi
else
  log "=== STAGE 1 skipped (--from-stage ${FROM_STAGE}) ==="
fi

# ==============================================================================
# STAGE 2 -- COVARE via PBS job array
# ==============================================================================
if [[ "${FROM_STAGE}" -le 2 ]]; then
  log "=== STAGE 2: COVARE (PBS job array) ==="

  if [[ ! -f "${MANIFEST}" ]]; then
    echo "ERROR: run_manifest.csv not found at ${MANIFEST}." >&2
    echo "       Run stage 1 first or ensure configs/run_manifest.csv exist." >&2
    exit 1
  fi

  N_TOTAL=$(( $(wc -l < "${MANIFEST}") - 1 ))
  log "  Manifest: ${MANIFEST} (${N_TOTAL} conditions)"
  log "  Submitting PBS array (throttle=${ARRAY_THROTTLE})..."

  run bash "${SCRIPT_DIR}/submit_simexphap_pbs.sh" \
      --array-throttle "${ARRAY_THROTTLE}"

  if [[ "${SKIP_PBS_WAIT}" == "true" ]]; then
    log "  --skip-pbs-wait: PBS array submitted; not waiting for completion."
    log "  Re-run with --from-stage 3 once the array finishes."
    log "  Monitor: bash ${SCRIPT_DIR}/check_simexphap_status.sh"
    exit 0
  fi

  log "  Waiting for PBS array to complete (polling every 60 s)..."
  log "  Live status: bash ${SCRIPT_DIR}/check_simexphap_status.sh"

  if [[ "${DRY_RUN}" == "false" ]]; then
    while true; do
      N_OK=$(grep -rl   "^OK$"   "${LOG_DIR}"/.status_* 2>/dev/null | wc -l || true)
      N_FAIL=$(grep -rl "^FAIL$" "${LOG_DIR}"/.status_* 2>/dev/null | wc -l || true)
      N_DONE=$(( N_OK + N_FAIL ))
      log "  Progress: ${N_DONE}/${N_TOTAL} done  (OK=${N_OK}  FAIL=${N_FAIL})"
      [[ "${N_DONE}" -ge "${N_TOTAL}" ]] && break
      sleep 60
    done

    if [[ "${N_FAIL}" -gt 0 ]]; then
      log "  WARNING: ${N_FAIL} condition(s) failed. Logs in ${LOG_DIR}/"
      for f in "${LOG_DIR}"/.status_*; do
        [[ "$(cat "${f}" 2>/dev/null)" == "FAIL" ]] && \
          log "    FAIL: $(basename "${f}" | sed 's/^\.status_//')"
      done
      log "  Proceeding to Stage 3 with available results."
    fi
  fi

  log "  Stage 2 complete. Results in ${RESULTS_DIR}"
else
  log "=== STAGE 2 skipped (--from-stage ${FROM_STAGE}) ==="
fi

# ==============================================================================
# STAGE 3 -- D_eff validation analysis
# ==============================================================================
if [[ "${FROM_STAGE}" -le 3 ]]; then
  log "=== STAGE 3: D_eff validation analysis ==="

  N_PCA=$(find "${RESULTS_DIR}" -name "windows_pca_summary.tsv" 2>/dev/null | wc -l || true)
  if [[ "${N_PCA}" -eq 0 ]]; then
    echo "ERROR: No windows_pca_summary.tsv files found under ${RESULTS_DIR}." >&2
    echo "       Complete Stage 2 before running Stage 3." >&2
    exit 1
  fi
  log "  Found ${N_PCA} windows_pca_summary.tsv file(s)"
  log "  Running analyze_deff_validation.R:"
  log "    --pca-root   ${RESULTS_DIR}"
  log "    --truth-dir  ${INPUT_DIR}"
  log "    --outdir     ${VALIDATION_OUTDIR}"

  run Rscript "${SCRIPT_DIR}/analyze_deff_validation.R" \
      --pca-root  "${RESULTS_DIR}" \
      --truth-dir "${INPUT_DIR}" \
      --outdir    "${VALIDATION_OUTDIR}"

  log "  Stage 3 complete. Outputs:"
  if [[ "${DRY_RUN}" == "false" ]]; then
    for f in \
      condition_groundtruth.tsv \
      selected_windows.tsv \
      calibration_table.tsv \
      calibration_statistics.tsv \
      spatial_deff.tsv \
      figures/Deff_vs_Kinitial.pdf \
      figures/Deff_vs_realized_Keff.pdf \
      figures/Deff_relative_background_vs_K.pdf \
      figures/Deff_spatial_profiles.pdf; do
      fp="${VALIDATION_OUTDIR}/${f}"
      if [[ -f "${fp}" ]]; then
        log "    [OK] ${fp}"
      else
        log "    [??] ${fp}  (not found)"
      fi
    done
  fi
else
  log "=== STAGE 3 skipped (--from-stage ${FROM_STAGE}) ==="
fi

echo "=============================================================="
log "Pipeline complete."
echo "=============================================================="

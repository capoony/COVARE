#!/usr/bin/env bash
# ==============================================================================
# check_simexphap_status.sh
#
# Tallies the completion status of the COVARE SimExpHap runs based on
# the .status_<run_name> marker files written by pbs_run_simexphap.sh into
# datapaper/results/simulations/SimHapDeff/logs/.
#
# Usage:
#   bash datapaper/shell/simulations/SimHapDeff/check_simexphap_status.sh
# ==============================================================================
set -uo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
SCRIPT_DIR="${PROJECT_ROOT}/shell/simulations/SimHapDeff"
LOG_DIR="${PROJECT_ROOT}/results/simulations/SimHapDeff/logs"
MANIFEST="${PROJECT_ROOT}/results/simulations/SimHapDeff/run_manifest.csv"

N_TOTAL=0
[[ -f "${MANIFEST}" ]] && N_TOTAL=$(( $(wc -l < "${MANIFEST}") - 1 ))

N_OK=$(grep -rl "^OK$"   "${LOG_DIR}"/.status_* 2>/dev/null | wc -l)
N_FAIL=$(grep -rl "^FAIL$" "${LOG_DIR}"/.status_* 2>/dev/null | wc -l)
N_DONE=$(( N_OK + N_FAIL ))
N_PENDING=$(( N_TOTAL - N_DONE ))

echo "=============================================================="
echo " COVARE SimExpHap status"
echo "=============================================================="
echo " Total conditions (manifest): ${N_TOTAL}"
echo " Completed OK:                ${N_OK}"
echo " Failed:                      ${N_FAIL}"
echo " Pending / running:           ${N_PENDING}"
echo "=============================================================="

if [[ "${N_FAIL}" -gt 0 ]]; then
  echo "Failed runs:"
  for f in "${LOG_DIR}"/.status_*; do
    [[ "$(cat "${f}" 2>/dev/null)" == "FAIL" ]] && \
      basename "${f}" | sed 's/^\.status_//'
  done
  echo "--------------------------------------------------------------"
  echo "Inspect logs at: ${LOG_DIR}/<run_name>.log"
fi

if command -v qstat >/dev/null 2>&1 && [[ -f "${SCRIPT_DIR}/.last_pbs_jobid" ]]; then
  JOB_ID=$(cat "${SCRIPT_DIR}/.last_pbs_jobid")
  echo "--------------------------------------------------------------"
  echo "PBS array status for job ${JOB_ID}:"
  qstat -t "${JOB_ID}" 2>/dev/null || \
    echo "(no active PBS job found - may have completed or been purged)"
fi
exit 0

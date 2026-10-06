#!/usr/bin/env bash
# ==============================================================================
# submit_simexphap_pbs.sh
#
# Submits the COVARE SimExpHap run (16 conditions; see
# datapaper/results/simulations/SimHapDeff/run_manifest.csv) to the PBS/Torque scheduler as a single
# PBS job array, one array task per condition (K × s × r × af combination).
#
# Each array task requests 64 CPUs / 128 GB / 12 h walltime, matching
# compute.threads=64 set in every config. At 64 CPUs per task and ~230 usable
# CPUs on the node, up to 3 tasks can run concurrently (default throttle).
#
# Usage:
#   bash submit_simexphap_pbs.sh [options]
#
# Options:
#   --limit N            Only submit array tasks 1..N (smoke-testing)
#   --walltime HH:MM:SS  Per-task walltime            [default: 12:00:00]
#   --ncpus N            CPUs per task                [default: 64]
#   --mem SIZE           Memory per task              [default: 128gb]
#   --array-throttle N   Max concurrently running tasks [default: 3]
#   -h, --help           Show this help
#
# After submission, monitor with:
#   qstat -t <jobid>[]
#   bash datapaper/shell/simulations/SimHapDeff/check_simexphap_status.sh
# ==============================================================================
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
SCRIPT_DIR="${PROJECT_ROOT}/shell/simulations/SimHapDeff"
MANIFEST="${PROJECT_ROOT}/results/simulations/SimHapDeff/run_manifest.csv"
LOG_DIR="${PROJECT_ROOT}/results/simulations/SimHapDeff/logs"
mkdir -p "${LOG_DIR}/pbs"

if [[ ! -f "${MANIFEST}" ]]; then
  echo "ERROR: run_manifest.csv not found at ${MANIFEST}." >&2
  exit 1
fi

N_TOTAL=$(( $(wc -l < "${MANIFEST}") - 1 ))

LIMIT=0
WALLTIME="12:00:00"
NCPUS=64
MEM="128gb"
THROTTLE=3

while [[ $# -gt 0 ]]; do
  case "$1" in
    --limit)         LIMIT="$2";    shift 2 ;;
    --walltime)      WALLTIME="$2"; shift 2 ;;
    --ncpus)         NCPUS="$2";    shift 2 ;;
    --mem)           MEM="$2";      shift 2 ;;
    --array-throttle) THROTTLE="$2"; shift 2 ;;
    -h|--help) sed -n '2,30p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

N_JOBS=${N_TOTAL}
[[ "${LIMIT}" -gt 0 ]] && N_JOBS=${LIMIT}

ARRAY_SPEC="1-${N_JOBS}%${THROTTLE}"

echo "=============================================================="
echo " COVARE SimExpHap :: PBS submission"
echo " Manifest:            ${MANIFEST}"
echo " Total conditions:    ${N_TOTAL}"
echo " Submitting tasks:    ${ARRAY_SPEC}"
echo " Resources per task:  ncpus=${NCPUS}, mem=${MEM}, walltime=${WALLTIME}"
echo " Log dir:             ${LOG_DIR}/pbs/"
echo "=============================================================="

JOB_ID=$(qsub \
  -N haploPCA_SimExpHap \
  -J "${ARRAY_SPEC}" \
  -l "select=1:ncpus=${NCPUS}:mem=${MEM}" \
  -l "walltime=${WALLTIME}" \
  -j oe \
  -o "${LOG_DIR}/pbs/" \
  "${SCRIPT_DIR}/pbs_run_simexphap.sh")

echo "Submitted PBS job array: ${JOB_ID}"
echo "${JOB_ID}" > "${SCRIPT_DIR}/.last_pbs_jobid"
echo "Monitor with:  qstat -t ${JOB_ID}"
echo "Or:            bash ${SCRIPT_DIR}/check_simexphap_status.sh"
exit 0

#!/usr/bin/env bash
# ==============================================================================
# pbs_run_simexphap.sh
#
# PBS job-array worker script: runs ONE COVARE pipeline (the repository's
# shell/main.sh,
# stages 00-10) for the config file at row ${PBS_ARRAY_INDEX} of
# datapaper/results/simulations/SimHapDeff/run_manifest.csv.
#
# Intended to be submitted as a PBS job array (see submit_simexphap_pbs.sh),
# one array task per condition (K × s × r × af combination; 16 tasks total).
#
# Each task uses 64 CPUs matching compute.threads=64 in every config.
#
# Not meant to be run directly, but can be for debugging a single task by
# setting PBS_ARRAY_INDEX manually, e.g.:
#   PBS_ARRAY_INDEX=1 bash pbs_run_simexphap.sh
# ==============================================================================
#PBS -N COVARE_SimExpHap
#PBS -j oe
# Relative to the directory from which qsub is run (the project root;
# submit_simexphap_pbs.sh also passes -o explicitly, which overrides this).
#PBS -o datapaper/results/simulations/SimHapDeff/logs/pbs/
#PBS -l select=1:ncpus=64:mem=128gb
#PBS -l walltime=12:00:00

set -uo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"  # data-paper root
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # COVARE repo root (core pipeline)
MANIFEST="${PROJECT_ROOT}/results/simulations/SimHapDeff/run_manifest.csv"
LOG_DIR="${PROJECT_ROOT}/results/simulations/SimHapDeff/logs"
mkdir -p "${LOG_DIR}" "${LOG_DIR}/pbs"

# Allow manual override via positional argument (for debugging)
if [[ -z "${PBS_ARRAY_INDEX:-}" ]]; then
  if [[ -n "${1:-}" ]]; then
    PBS_ARRAY_INDEX="$1"
  else
    echo "ERROR: PBS_ARRAY_INDEX not set and no index given as \$1." >&2
    exit 1
  fi
fi

# run_manifest.csv has a header row; array index 1 => data row 1 (line 2).
# Columns: run_name, K, s, r, af, config_path, output_dir
LINE=$(awk -F',' -v idx="${PBS_ARRAY_INDEX}" 'NR==idx+1{print; exit}' "${MANIFEST}")
if [[ -z "${LINE}" ]]; then
  echo "ERROR: No manifest row for array index ${PBS_ARRAY_INDEX} in ${MANIFEST}" >&2
  exit 1
fi

RUN_NAME=$(echo   "${LINE}" | awk -F',' '{print $1}' | tr -d '"')
CONFIG_PATH=$(echo "${LINE}" | awk -F',' '{print $6}' | tr -d '"')

echo "=============================================================="
echo " PBS array task ${PBS_ARRAY_INDEX} :: run_name=${RUN_NAME}"
echo " Config:  ${CONFIG_PATH}"
echo " Host:    $(hostname)  Date: $(date)"
echo "=============================================================="

if [[ ! -f "${CONFIG_PATH}" ]]; then
  echo "ERROR: Config file not found: ${CONFIG_PATH}" >&2
  exit 1
fi

LOG_FILE="${LOG_DIR}/${RUN_NAME}.log"

if bash "${REPO_ROOT}/shell/main.sh" \
      --config "${CONFIG_PATH}" \
      --from-stage 00 \
      --install-deps \
      > "${LOG_FILE}" 2>&1; then
  echo "OK" > "${LOG_DIR}/.status_${RUN_NAME}"
  echo "[OK]   ${RUN_NAME}"
  exit 0
else
  echo "FAIL" > "${LOG_DIR}/.status_${RUN_NAME}"
  echo "[FAIL] ${RUN_NAME} (see ${LOG_FILE})"
  exit 1
fi

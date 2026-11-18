#!/usr/bin/env bash
# ==============================================================================
# pbs_run_one_fullsnp.sh
#
# PBS array worker for the FINAL full-SNP COVARE benchmark (neutral + selection,
# no subsampling). One array task = one pipeline run, requesting 100 CPUs.
# No queue is named: the scheduler routes by CPU request. compute.threads in
# each config must equal the requested ncpus (100). Nothing checks this
# automatically, so verify it before submitting.
#
# The manifest is passed via FULLSNP_MANIFEST (a CSV with run_name,config_path,
# output_dir and a header row). Status markers go to the status directory given
# in FULLSNP_STATUS. Output is written only under the config's output_dir.
# ==============================================================================
#PBS -N covare_fullsnp
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=200gb
#PBS -l walltime=72:00:00

set -uo pipefail
export PATH="/usr/bin:${PATH}"

PROJECT_ROOT="/media/inter/mkapun/projects/HaplotypePCA"
MANIFEST="${FULLSNP_MANIFEST:?FULLSNP_MANIFEST not set}"
STATUS="${FULLSNP_STATUS:?FULLSNP_STATUS not set}"
mkdir -p "$STATUS"

if [[ -z "${PBS_ARRAY_INDEX:-}" ]]; then
  PBS_ARRAY_INDEX="${1:?need array index}"
fi

LINE=$(awk -F',' -v idx="$PBS_ARRAY_INDEX" 'NR==idx+1{print; exit}' "$MANIFEST")
if [[ -z "$LINE" ]]; then
  echo "ERROR: no manifest row for index ${PBS_ARRAY_INDEX}" >&2
  exit 1
fi
RUN_NAME=$(echo "$LINE" | awk -F',' '{print $1}' | tr -d '"')
CONFIG_PATH=$(echo "$LINE" | awk -F',' '{print $2}' | tr -d '"')

LOG="${STATUS}/${RUN_NAME}.log"
rm -f "${STATUS}/${RUN_NAME}.OK" "${STATUS}/${RUN_NAME}.FAIL" "${STATUS}/${RUN_NAME}.INTERRUPTED"

if [[ ! -f "$CONFIG_PATH" ]]; then
  echo "ERROR: config not found: $CONFIG_PATH" >&2
  echo FAIL > "${STATUS}/${RUN_NAME}.FAIL"
  exit 1
fi

bash "${PROJECT_ROOT}/shell/main.sh" --config "$CONFIG_PATH" --install-deps > "$LOG" 2>&1
rc=$?
if [[ $rc -eq 0 ]]; then
  echo OK > "${STATUS}/${RUN_NAME}.OK"
elif [[ $rc -ge 128 ]]; then
  echo INTERRUPTED > "${STATUS}/${RUN_NAME}.INTERRUPTED"
else
  echo FAIL > "${STATUS}/${RUN_NAME}.FAIL"
fi
exit $rc

#!/usr/bin/env bash
# ==============================================================================
# Run_Window_Rules_Rerun.sh
#
# Re-runs ONLY stages 06 (PC-score models) and 07 (multiple testing) for the
# neutral window analysis under the revised rules. Inputs are read from:
#   neutral/covare_results_rslope_newrules/dataset_NNN/04_pca   (linked from the
#   existing run; PCA is not repeated) and the configs in .../configs.
# Output: neutral/covare_results_rslope_newrules/dataset_NNN/05_pc_models and
#   06_multiple_testing. Status markers in .../status_windows.
# Two datasets run at a time. Completed datasets (.OK) are skipped.
#
# Usage: bash Run_Window_Rules_Rerun.sh
# ==============================================================================
set -u
export PATH="/usr/bin:${PATH}"
ROOT=/media/inter/mkapun/projects/HaplotypePCA
R=$ROOT/datapaper/results/simulations/SimParSpace/neutral/covare_results_rslope_newrules
STATUS=$R/status_windows
mkdir -p "$STATUS"
cd "$ROOT"

run_one() {
  c="$1"
  n=$(basename "$c" .yaml | sed 's/^config_//')
  if [ -f "$STATUS/$n.OK" ]; then echo "SKIP $n"; return 0; fi
  if bash shell/main.sh --config "$c" --stage 06 > "$STATUS/$n.log" 2>&1 \
     && bash shell/main.sh --config "$c" --stage 07 >> "$STATUS/$n.log" 2>&1; then
    echo OK > "$STATUS/$n.OK"; echo "OK $n"
  else
    echo FAIL > "$STATUS/$n.FAIL"; echo "FAIL $n"
  fi
}
export -f run_one
export STATUS ROOT

ls "$R"/configs/config_dataset_*.yaml | xargs -P 2 -I{} bash -c 'run_one "$@"' _ {}
echo ALLDONE

#!/usr/bin/env bash
# ==============================================================================
# main.sh
#
# Master orchestrator for the HaplotypePCA pipeline, implementing the
# analytical framework described in doc/FullDokumentation.tex:
#
#   evolutionary processes -> haplotype-frequency changes -> covariance among
#   linked SNPs -> low-dimensional allele-frequency structure -> PCA-derived
#   latent evolutionary trajectories -> statistical inference.
#
# Runs, in order:
#   00 check_dependencies    - verify/install required R packages
#   01 validate_input        - input validation and preprocessing
#   02 filter_snps           - SNP filtering
#   03 snpwise_models        - SNP-wise GLM/GLMM analysis
#   04 define_windows        - genomic window definition (physical + SNP-count)
#   05 pca_windows           - PCA within each genomic window
#   06 pc_models             - statistical models fitted to PC scores
#   07 bootstrap_stability   - PCA stability / bootstrap (optional)
#   08 permutations          - permutation tests (optional)
#   09 multiple_testing      - multiple-testing correction
#   10 candidate_regions     - SNP-wise vs PCA-based integration
#   11 figures               - publication-ready figures
#   12 report                - final HTML summary report
#
# Usage:
#   shell/main.sh --config <pipeline_config.yaml> [options]
#
# Options:
#   --config <file>       Path to the pipeline configuration file (required)
#   --stage <name|NN>      Run only a single named or numbered stage, then exit
#   --from-stage <NN>       Resume execution starting at stage NN
#   --dry-run               Print the planned commands without executing them
#   --force                 Force re-execution of all stages, ignoring
#                            existing completion markers
#   --install-deps          Allow stage 00 to automatically install missing
#                            R packages
#   --no-install-deps       Fail immediately in stage 00 if packages are missing
#   --threads <N>           Override compute.threads from the config
#   -h, --help              Show this help message and exit
#
# Exit codes: 0 success, 1 usage/config error, >1 stage failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

usage() {
  sed -n '2,45p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

CONFIG=""
ONLY_STAGE=""
FROM_STAGE=""
DRY_RUN="false"
FORCE="false"
INSTALL_DEPS=""
NO_INSTALL_DEPS=""
THREADS_OVERRIDE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="$2"; shift 2 ;;
    --stage) ONLY_STAGE="$2"; shift 2 ;;
    --from-stage) FROM_STAGE="$2"; shift 2 ;;
    --dry-run) DRY_RUN="true"; shift ;;
    --force) FORCE="true"; shift ;;
    --install-deps) INSTALL_DEPS="--install"; shift ;;
    --no-install-deps) NO_INSTALL_DEPS="--no-install"; shift ;;
    --threads) THREADS_OVERRIDE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $1 (use --help for usage)" ;;
  esac
done

[[ -z "$CONFIG" ]] && { usage; die "Missing required argument: --config"; }
[[ -f "$CONFIG" ]] || die "Config file not found: $CONFIG"

check_cmd Rscript

# ------------------------------------------------------------------------------
# Resolve output_dir and set up logging
#
# Per the documented convention (see config/pipeline_config.yaml header),
# relative paths in the config are resolved relative to the directory from
# which this script is invoked (the caller CWD), not relative to the
# location of the config file itself.
# ------------------------------------------------------------------------------
INVOCATION_DIR="$(pwd)"
CONFIG_ABS="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
OUTPUT_DIR=$(cfg_get "paths.output_dir" "$CONFIG_ABS")
[[ -z "$OUTPUT_DIR" ]] && die "Config error: paths.output_dir is not set."
if [[ "$OUTPUT_DIR" != /* ]]; then
  OUTPUT_DIR="${INVOCATION_DIR}/${OUTPUT_DIR}"
fi

create_output_dirs "$OUTPUT_DIR"
LOG_FILE="${OUTPUT_DIR}/logs/main_$(date '+%Y%m%d_%H%M%S').log"
export LOG_FILE

# Config-derived dry-run / force flags act as defaults; CLI flags override.
CFG_DRY_RUN=$(cfg_get "runtime.dry_run" "$CONFIG_ABS" "false")
CFG_FORCE=$(cfg_get "runtime.force_overwrite" "$CONFIG_ABS" "false")
[[ "$DRY_RUN" == "false" ]] && DRY_RUN=$(to_bool "$CFG_DRY_RUN")
[[ "$FORCE" == "false" ]] && FORCE=$(to_bool "$CFG_FORCE")

log_info "=============================================================="
log_info " HaplotypePCA pipeline"
log_info " Config:      $CONFIG_ABS"
log_info " Output dir:  $OUTPUT_DIR"
log_info " Dry run:     $DRY_RUN"
log_info " Force:       $FORCE"
log_info "=============================================================="

if [[ -n "$THREADS_OVERRIDE" ]]; then
  log_info "Overriding compute.threads with CLI value: $THREADS_OVERRIDE"
fi

# ------------------------------------------------------------------------------
# Stage table: id -> (name, script, args...)
# ------------------------------------------------------------------------------
declare -a STAGE_IDS=(00 01 02 03 04 05 06 07 08 09 10 11 12)
declare -A STAGE_NAMES=(
  [00]="check_dependencies"
  [01]="validate_input"
  [02]="filter_snps"
  [03]="snpwise_models"
  [04]="define_windows"
  [05]="pca_windows"
  [06]="pc_models"
  [07]="bootstrap_stability"
  [08]="permutations"
  [09]="multiple_testing"
  [10]="candidate_regions"
  [11]="figures"
  [12]="report"
)
declare -A STAGE_SCRIPTS=(
  [00]="${SCRIPT_DIR}/00_check_dependencies.sh"
  [01]="${SCRIPT_DIR}/01_validate_input.sh"
  [02]="${SCRIPT_DIR}/02_filter_snps.sh"
  [03]="${SCRIPT_DIR}/03_snpwise_models.sh"
  [04]="${SCRIPT_DIR}/04_define_windows.sh"
  [05]="${SCRIPT_DIR}/05_pca_windows.sh"
  [06]="${SCRIPT_DIR}/06_pc_models.sh"
  [07]="${SCRIPT_DIR}/07_bootstrap_stability.sh"
  [08]="${SCRIPT_DIR}/08_permutations.sh"
  [09]="${SCRIPT_DIR}/09_multiple_testing.sh"
  [10]="${SCRIPT_DIR}/10_candidate_regions.sh"
  [11]="${SCRIPT_DIR}/11_figures.sh"
  [12]="${SCRIPT_DIR}/12_report.sh"
)

resolve_stage_id() {
  local key="$1"
  for id in "${STAGE_IDS[@]}"; do
    if [[ "$id" == "$key" || "${STAGE_NAMES[$id]}" == "$key" ]]; then
      echo "$id"
      return 0
    fi
  done
  return 1
}

run_one_stage() {
  local id="$1"
  local name="${STAGE_NAMES[$id]}"
  local script="${STAGE_SCRIPTS[$id]}"
  [[ -x "$script" || -f "$script" ]] || die "Stage script not found: $script"

  local extra_args=()
  if [[ "$id" == "00" ]]; then
    extra_args=(--log-dir "${OUTPUT_DIR}/logs")
    [[ -n "$INSTALL_DEPS" ]] && extra_args+=("$INSTALL_DEPS")
    [[ -n "$NO_INSTALL_DEPS" ]] && extra_args+=("$NO_INSTALL_DEPS")
  else
    extra_args=(--config "$CONFIG_ABS")
  fi

  run_stage "$id" "$name" "$OUTPUT_DIR" "$DRY_RUN" "$FORCE" -- bash "$script" "${extra_args[@]}"
}

# ------------------------------------------------------------------------------
# Determine which stages to run
# ------------------------------------------------------------------------------
if [[ -n "$ONLY_STAGE" ]]; then
  SID=$(resolve_stage_id "$ONLY_STAGE") || die "Unknown stage: $ONLY_STAGE"
  log_info "Running single stage: ${SID} (${STAGE_NAMES[$SID]})"
  if ! run_one_stage "$SID"; then
    die "Stage ${SID} (${STAGE_NAMES[$SID]}) failed. See log: $LOG_FILE"
  fi
  log_info "Requested stage completed successfully."
  exit 0
fi

START_INDEX=0
if [[ -n "$FROM_STAGE" ]]; then
  SID=$(resolve_stage_id "$FROM_STAGE") || die "Unknown stage: $FROM_STAGE"
  for i in "${!STAGE_IDS[@]}"; do
    [[ "${STAGE_IDS[$i]}" == "$SID" ]] && START_INDEX=$i && break
  done
  log_info "Resuming pipeline from stage ${SID} (${STAGE_NAMES[$SID]})"
fi

for i in "${!STAGE_IDS[@]}"; do
  [[ $i -lt $START_INDEX ]] && continue
  id="${STAGE_IDS[$i]}"
  if ! run_one_stage "$id"; then
    die "Pipeline halted: stage ${id} (${STAGE_NAMES[$id]}) failed. See log: $LOG_FILE"
  fi
done

log_info "=============================================================="
log_info " HaplotypePCA pipeline completed successfully."
log_info " Final report: ${OUTPUT_DIR}/11_reports/pipeline_summary_report.html"
log_info "=============================================================="
exit 0

#!/usr/bin/env bash
# ==============================================================================
# lib_common.sh
#
# Shared Bash helper functions for the HaplotypePCA pipeline: logging,
# dependency checks, config-value extraction (via R/yaml), stage completion
# markers for restartability, and dry-run support.
#
# Source this file from every orchestration script:
#   source "$(dirname "${BASH_SOURCE[0]}")/lib_common.sh"
# ==============================================================================

# Guard against re-sourcing.
if [[ -n "${HAPLOTYPEPCA_LIB_COMMON_LOADED:-}" ]]; then
  return 0 2>/dev/null || exit 0
fi
HAPLOTYPEPCA_LIB_COMMON_LOADED=1

# ------------------------------------------------------------------------------
# Colors (disabled automatically when not attached to a terminal)
# ------------------------------------------------------------------------------
if [[ -t 1 ]]; then
  C_RED=$'\033[31m'; C_GREEN=$'\033[32m'; C_YELLOW=$'\033[33m'
  C_BLUE=$'\033[34m'; C_RESET=$'\033[0m'
else
  C_RED=""; C_GREEN=""; C_YELLOW=""; C_BLUE=""; C_RESET=""
fi

# ------------------------------------------------------------------------------
# Logging
# ------------------------------------------------------------------------------
# All logging goes to stderr AND, if LOG_FILE is set, appended to that file.
_log_ts() { date '+%Y-%m-%d %H:%M:%S'; }

log_info() {
  local msg="[$(_log_ts)] [INFO] $*"
  echo "${C_GREEN}${msg}${C_RESET}" >&2
  if [[ -n "${LOG_FILE:-}" ]]; then
    echo "$msg" >>"$LOG_FILE"
  fi
  return 0
}

log_warn() {
  local msg="[$(_log_ts)] [WARN] $*"
  echo "${C_YELLOW}${msg}${C_RESET}" >&2
  if [[ -n "${LOG_FILE:-}" ]]; then
    echo "$msg" >>"$LOG_FILE"
  fi
  return 0
}

log_error() {
  local msg="[$(_log_ts)] [ERROR] $*"
  echo "${C_RED}${msg}${C_RESET}" >&2
  if [[ -n "${LOG_FILE:-}" ]]; then
    echo "$msg" >>"$LOG_FILE"
  fi
  return 0
}

die() {
  log_error "$*"
  exit 1
}

# ------------------------------------------------------------------------------
# Command existence check
# ------------------------------------------------------------------------------
check_cmd() {
  local cmd="$1"
  command -v "$cmd" >/dev/null 2>&1 || die "Required command not found in PATH: $cmd"
}

# ------------------------------------------------------------------------------
# Config value extraction
#
# cfg_get <yaml_path> <config_file> [default]
#   <yaml_path> is a dot-separated path, e.g. "paths.af_matrix" or
#   "windows.physical" (which returns a JSON-encoded array/list for complex
#   values). Scalars are returned as plain text; NULL/missing keys return
#   the supplied default (or empty string).
# ------------------------------------------------------------------------------
cfg_get() {
  local path="$1"
  local config_file="$2"
  local default="${3:-}"
  local value
  value=$(Rscript --vanilla -e '
    suppressWarnings(suppressMessages(library(yaml)))
    args <- commandArgs(trailingOnly = TRUE)
    path <- args[1]; cfg_file <- args[2]
    cfg <- yaml::read_yaml(cfg_file)
    keys <- strsplit(path, "\\.")[[1]]
    val <- cfg
    for (k in keys) {
      if (is.list(val) && k %in% names(val)) {
        val <- val[[k]]
      } else {
        val <- NULL
        break
      }
    }
    if (is.null(val)) {
      cat("")
    } else if (is.list(val) || length(val) > 1) {
      cat(jsonlite::toJSON(val, auto_unbox = TRUE))
    } else {
      cat(as.character(val))
    }
  ' "$path" "$config_file" 2>/dev/null)
  if [[ -z "$value" ]]; then
    echo "$default"
  else
    echo "$value"
  fi
}

# ------------------------------------------------------------------------------
# Path resolution relative to a base directory (used for config paths)
# ------------------------------------------------------------------------------
resolve_path() {
  local p="$1"
  local base="$2"
  if [[ -z "$p" ]]; then
    echo ""
    return 0
  fi
  if [[ "$p" = /* ]]; then
    echo "$p"
  else
    echo "${base}/${p}"
  fi
}

# ------------------------------------------------------------------------------
# Stage completion markers (restartability)
#
# Markers live under <output_dir>/logs/.stage_complete_<NN>_<name>
# ------------------------------------------------------------------------------
stage_marker_path() {
  local output_dir="$1"
  local stage_id="$2"
  echo "${output_dir}/logs/.stage_complete_${stage_id}"
}

stage_is_complete() {
  local output_dir="$1"
  local stage_id="$2"
  local marker
  marker=$(stage_marker_path "$output_dir" "$stage_id")
  [[ -f "$marker" ]]
}

stage_mark_complete() {
  local output_dir="$1"
  local stage_id="$2"
  local marker
  marker=$(stage_marker_path "$output_dir" "$stage_id")
  mkdir -p "$(dirname "$marker")"
  date '+%Y-%m-%d %H:%M:%S' >"$marker"
}

stage_clear_marker() {
  local output_dir="$1"
  local stage_id="$2"
  local marker
  marker=$(stage_marker_path "$output_dir" "$stage_id")
  rm -f "$marker"
}

# ------------------------------------------------------------------------------
# Run a stage: handles dry-run, force-overwrite skip logic, timing, and
# stage-completion marking. Usage:
#   run_stage <stage_id> <human_name> <output_dir> <dry_run> <force> -- <cmd...>
# ------------------------------------------------------------------------------
run_stage() {
  local stage_id="$1"; shift
  local human_name="$1"; shift
  local output_dir="$1"; shift
  local dry_run="$1"; shift
  local force="$1"; shift
  if [[ "$1" == "--" ]]; then shift; fi

  if [[ "$force" != "true" ]] && stage_is_complete "$output_dir" "$stage_id"; then
    log_info "Stage ${stage_id} (${human_name}) already completed - skipping (use --force to rerun)."
    return 0
  fi

  log_info "Stage ${stage_id}: ${human_name}"
  log_info "Command: $*"

  if [[ "$dry_run" == "true" ]]; then
    log_info "[DRY-RUN] Skipping execution of stage ${stage_id}."
    return 0
  fi

  local start_ts end_ts elapsed
  start_ts=$(date +%s)
  if ! "$@"; then
    log_error "Stage ${stage_id} (${human_name}) FAILED."
    return 1
  fi
  end_ts=$(date +%s)
  elapsed=$((end_ts - start_ts))
  log_info "Stage ${stage_id} (${human_name}) completed in ${elapsed}s."
  stage_mark_complete "$output_dir" "$stage_id"
  return 0
}

# ------------------------------------------------------------------------------
# Ensure the standard output directory structure exists
# ------------------------------------------------------------------------------
create_output_dirs() {
  local root="$1"
  local sub
  for sub in 00_validation 01_filtered_data 02_snp_models 03_windows 04_pca \
             05_pc_models 06_bootstrap 07_permutations 08_multiple_testing \
             09_candidate_regions 10_figures 11_reports logs; do
    mkdir -p "${root}/${sub}"
  done
}

# ------------------------------------------------------------------------------
# Boolean-ish string coercion used for cfg-derived flags
# ------------------------------------------------------------------------------
to_bool() {
  local v
  v=$(echo "$1" | tr '[:upper:]' '[:lower:]')
  case "$v" in
    true|yes|1) echo "true" ;;
    *) echo "false" ;;
  esac
}

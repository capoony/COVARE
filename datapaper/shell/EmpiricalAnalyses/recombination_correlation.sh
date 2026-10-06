#!/usr/bin/env bash
# ==============================================================================
# 11_recombination_correlation.sh -> recombination_correlation.sh

#
# Correlates per-window effective dimensionality (D_eff) with the Comeron
# et al. Drosophila melanogaster genetic map. Wraps
# R/run_recombination_correlation.R and uses EXCLUSIVELY the "R6 Recomb
# Melanogaster" worksheet (release 6 genome coordinates) of the Comeron xlsx
# (datapaper/data/RecombinationMap/Comeron_recomb_rates.xlsx) - the R5 sheet is
# deliberately never used, since the bundled D. melanogaster datasets are
# aligned to release 6 coordinates.
#
# IMPORTANT (species scope): this analysis is restricted to the D.
# melanogaster datasets bundled with this repository (Martins 2014 and
# Tobler 2014). Barghi et al. (2017) is D. simulans, so it is deliberately
# EXCLUDED here - the Comeron recombination map is D. melanogaster-specific
# and its genomic coordinates are not valid for D. simulans, even though
# chromosome-arm names happen to match.
#
# The 100 kb NON-OVERLAPPING physical windows needed for a statistically valid
# correlation (see below) are computed INSIDE the standard result directories
# (datapaper/results/EmiricalAnalyses/results_Martins2014 and
# datapaper/results/EmiricalAnalyses/results_Tobler2014): the dataset configs
# (datapaper/results/EmiricalAnalyses/config/{martins_2014,tobler_2014}_config.yaml)
# define the window schedule used by the COVARE pipeline, and both now
# include a physical size=100000 / step=100000 definition in addition to the
# original overlapping windows. Only the cheap window stages (04 define_windows
# and 05 pca_windows -> 04_pca/windows_pca_summary.tsv) have to be (re)run for
# this; the expensive SNP-wise models (stage 03) do NOT depend on the window
# schedule and are therefore never recomputed by this stage.
#
# Why 100 kb non-overlapping windows: they tile each chromosome once and
# therefore map ONE-TO-ONE onto the Comeron 100 kb map bins, so each window is
# an independent observation with its own recombination-rate estimate. The
# overlapping 50 kb/10 kb windows pseudo-replicate (11-13k windows collapse
# onto only ~330 distinct map bins), which inflates the window-level
# p-values; with the 100 kb windows the window-level correlation is
# statistically valid (no shared map bins, no overlapping genomic material).
#
# Downloads the Comeron recombination-map xlsx on first use (cached under
# datapaper/data/RecombinationMap/) if not already present, then runs the R analysis
# script against all configured pipeline result directories.
#
# Arguments:
#   --recomb-xlsx <file>    Path to the Comeron xlsx (downloaded automatically
#                           to datapaper/data/RecombinationMap/ if not supplied/found;
#                           only the worksheet starting with "R6" is used)
#   --sheet <name>          Worksheet prefix/name to use (default: "R6 Recomb
#                           Melanogaster"; falls back to any sheet starting
#                           with "R6" if the exact name is not present)
#   --outdir <dir>          Output directory (default:
#                           datapaper/results/EmiricalAnalyses/recombination_correlation)
#   --datasets <list>       Comma-separated Name=output_dir pairs, D.
#                           melanogaster datasets ONLY (default: the bundled
#                           Martins2014 + Tobler2014 result directories, which
#                           include the 100 kb non-overlapping windows)
#
# Exit codes: 0 success, non-zero on failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATAPAPER_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
REPO_ROOT="$(cd "${DATAPAPER_ROOT}/.." && pwd)"
source "${REPO_ROOT}/shell/lib_common.sh"

RECOMB_URL="https://comeron.lab.uiowa.edu/sites/comeron.lab.uiowa.edu/files/2023-01/Dmelanogaster-Crossover%20Rates-All-Chromosomes-100kb.R5%20%26%20R6.xlsx"
RECOMB_XLSX="${DATAPAPER_ROOT}/data/RecombinationMap/Comeron_recomb_rates.xlsx"
SHEET="R6 Recomb Melanogaster"
OUTDIR="${DATAPAPER_ROOT}/results/EmiricalAnalyses/recombination_correlation"

CONFIG_DIR="${DATAPAPER_ROOT}/results/EmiricalAnalyses/config"
MARTINS_CONFIG="${CONFIG_DIR}/martins_2014_config.yaml"
TOBLER_CONFIG="${CONFIG_DIR}/tobler_2014_config.yaml"
MARTINS_OUT="${DATAPAPER_ROOT}/results/EmiricalAnalyses/results_Martins2014"
TOBLER_OUT="${DATAPAPER_ROOT}/results/EmiricalAnalyses/results_Tobler2014"

DATASETS="Martins2014=${MARTINS_OUT},Tobler2014=${TOBLER_OUT}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --recomb-xlsx) RECOMB_XLSX="$2"; shift 2 ;;
    --sheet) SHEET="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --datasets) DATASETS="$2"; shift 2 ;;
    *) die "Unknown argument: $1" ;;
  esac
done
# Safety guard: this stage is D. melanogaster-only (Comeron map). Refuse to
# proceed if a Barghi/simulans dataset is (accidentally) requested.
if echo "$DATASETS" | grep -qi "barghi"; then
  die "Refusing to run: Barghi et al. (2017) is D. simulans and is not compatible with the D. melanogaster Comeron recombination map. Only pass D. melanogaster datasets (e.g. Martins2014, Tobler2014) via --datasets."
fi

check_cmd Rscript

if [[ ! -f "$RECOMB_XLSX" ]]; then
  log_info "Comeron recombination-map xlsx not found at $RECOMB_XLSX; downloading ..."
  mkdir -p "$(dirname "$RECOMB_XLSX")"
  check_cmd wget
  wget -q -O "$RECOMB_XLSX" "$RECOMB_URL" || die "Failed to download recombination map from $RECOMB_URL"
  log_info "Downloaded recombination map to $RECOMB_XLSX"
else
  log_info "Using cached recombination-map xlsx: $RECOMB_XLSX"
fi

mkdir -p "$OUTDIR"

# ------------------------------------------------------------------------------
# Ensure the 100 kb NON-OVERLAPPING physical windows (physical 100000/100000)
# exist in a dataset's 04_pca/windows_pca_summary.tsv. They are produced by the
# COVARE pipeline stages 04+05, which use the window schedule from the
# dataset's config file (already includes the 100 kb definition). Only these
# fast stages are (re)run if the summaries are stale - stage 03 (SNP-wise
# models) does NOT depend on the window schedule and is never recomputed here.
# ------------------------------------------------------------------------------
ensure_100kb_windows() {
  local name="$1" outdir="$2" config="$3"
  local summary="${outdir}/04_pca/windows_pca_summary.tsv"
  if [[ -f "$summary" ]] && grep -Eq 'physical[[:space:]]+100000[[:space:]]+100000[[:space:]]' "$summary"; then
    log_info "[100kb] 100 kb non-overlapping windows already present in ${name} - nothing to do."
    return 0
  fi
  log_info "[100kb] 100 kb non-overlapping windows missing in ${name} - adding them via pipeline stages 04+05 ..."
  [[ -f "$config" ]] || die "Config file not found: $config"
  if ! grep -q "size_bp: 100000" "$config"; then
    die "Config $config does not define the 100 kb non-overlapping windows (physical size_bp: 100000, step_bp: 100000). Add this window definition to windows.physical first."
  fi
  bash "${REPO_ROOT}/shell/main.sh" --config "$config" --stage 04 --force
  bash "${REPO_ROOT}/shell/main.sh" --config "$config" --stage 05 --force
  log_info "[100kb] 100 kb non-overlapping windows added to ${name}."
}

# Only ensure the 100 kb windows for the datasets actually requested via
# --datasets (the data paper uses Tobler 2014 only).
if [[ "$DATASETS" == *Martins2014* ]]; then
  ensure_100kb_windows "Martins2014" "$MARTINS_OUT" "$MARTINS_CONFIG"
fi
if [[ "$DATASETS" == *Tobler2014* ]]; then
  ensure_100kb_windows "Tobler2014" "$TOBLER_OUT" "$TOBLER_CONFIG"
fi

log_info "Running D. melanogaster recombination-rate correlation (D_eff only) ..."
log_info "  Recombination map: $RECOMB_XLSX (sheet: $SHEET)"
log_info "  Output directory:  $OUTDIR"
log_info "  Datasets:          $DATASETS"

Rscript "${REPO_ROOT}/R/run_recombination_correlation.R" \
  --recomb-xlsx "$RECOMB_XLSX" \
  --sheet "$SHEET" \
  --outdir "$OUTDIR" \
  --datasets "$DATASETS"

log_info "Recombination-map correlation stage finished successfully."
log_info "Report: ${OUTDIR}/recombination_correlation_report.md"
exit 0

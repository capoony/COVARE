#!/usr/bin/env bash
# ==============================================================================
# 11_recombination_correlation.sh

#
# Correlates per-window effective dimensionality (D_eff) with the Comeron
# et al. Drosophila melanogaster genetic map (v6 / release 6 genome
# coordinates by default). Wraps R/run_recombination_correlation.R.
#
# IMPORTANT (species scope): this analysis is restricted to the D.
# melanogaster datasets bundled with this repository (Martins 2014 and
# Tobler 2014). Barghi et al. (2017) is D. simulans, so it is deliberately
# EXCLUDED here - the Comeron recombination map is D. melanogaster-specific
# and its genomic coordinates are not valid for D. simulans, even though
# chromosome-arm names happen to match.
#
# Downloads the Comeron recombination-map xlsx on first use (cached under
# data/RecombinationMap/) if not already present, then runs the R analysis
# script against the requested pipeline result directories.
#
# Arguments:
#   --recomb-xlsx <file>   Path to the Comeron xlsx (downloaded automatically
#                          to data/RecombinationMap/ if not supplied/found)
#   --sheet <name>         Worksheet to use (default: "R6 Recomb Melanogaster")
#   --outdir <dir>         Output directory (default: results/recombination_correlation)
#   --datasets <list>      Comma-separated Name=output_dir pairs, D.
#                          melanogaster datasets ONLY (default: bundled
#                          Martins2014 + Tobler2014 result directories)
#
# Exit codes: 0 success, non-zero on failure.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
source "${SCRIPT_DIR}/lib_common.sh"

RECOMB_URL="https://comeron.lab.uiowa.edu/sites/comeron.lab.uiowa.edu/files/2023-01/Dmelanogaster-Crossover%20Rates-All-Chromosomes-100kb.R5%20%26%20R6.xlsx"
RECOMB_XLSX="${PROJECT_ROOT}/data/RecombinationMap/Comeron_recomb_rates.xlsx"
SHEET="R6 Recomb Melanogaster"
OUTDIR="${PROJECT_ROOT}/results/recombination_correlation"
DATASETS="Martins2014=${PROJECT_ROOT}/results/results_Martins2014,Tobler2014=${PROJECT_ROOT}/results/results_Tobler2014"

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

log_info "Running D. melanogaster recombination-rate correlation (D_eff only) ..."
log_info "  Recombination map: $RECOMB_XLSX (sheet: $SHEET)"
log_info "  Output directory:  $OUTDIR"
log_info "  Datasets:          $DATASETS"

Rscript "${SCRIPT_DIR}/../R/run_recombination_correlation.R" \
  --recomb-xlsx "$RECOMB_XLSX" \
  --sheet "$SHEET" \
  --outdir "$OUTDIR" \
  --datasets "$DATASETS"

log_info "Recombination-map correlation stage finished successfully."
log_info "Report: ${OUTDIR}/recombination_correlation_report.md"
exit 0

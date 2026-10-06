#!/usr/bin/env bash
# Run the COVARE pipeline (shell/main.sh) on all bundled empirical
# datasets, then the D. melanogaster recombination-rate correlation.
# For the Pristionchus dataset, the extra region figures (PC-score and SNP
# trajectories for the non-significant windows in ChrX:16,130,001-16,535,000)
# are generated as well.
# Options (--force, --install-deps, --no-install-deps, --dry-run) are handed
# straight to shell/main.sh for every dataset.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATAPAPER_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
REPO_ROOT="$(cd "${DATAPAPER_ROOT}/.." && pwd)"
RESULTS="${DATAPAPER_ROOT}/results/EmiricalAnalyses"
CONFIGS="${RESULTS}/config"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  echo "Usage: run_all_datasets.sh [options passed to shell/main.sh]"
  echo "Runs: Pristionchus data prep, martins_2014, pristionchus_2025, tobler_2014, recombination correlation,"
  echo "      Pristionchus ChrX region trajectory figures."
  echo "Options: --force, --install-deps, --no-install-deps, --dry-run"
  exit 0
fi

cd "${DATAPAPER_ROOT}"

# Download and convert the Pristionchus 2025 raw data (always re-runs).
bash "${SCRIPT_DIR}/PreparePristionchus.sh"

# One full pipeline run per dataset; configs live in
# datapaper/results/EmiricalAnalyses/config/ (run_all_datasets resolves them
# relative to the data-paper root). The core pipeline itself lives one level
# above datapaper/ in the repository.
bash "${REPO_ROOT}/shell/main.sh" --config "${CONFIGS}/martins_2014_config.yaml" "$@"
bash "${REPO_ROOT}/shell/main.sh" --config "${CONFIGS}/pristionchus_2025_config.yaml" "$@"
bash "${REPO_ROOT}/shell/main.sh" --config "${CONFIGS}/tobler_2014_config.yaml" "$@"

# Extra figures for the Pristionchus dataset: PC-score and SNP trajectories for
# the NON-significant windows in ChrX:16,130,001-16,535,000, drawn with the
# stage-09 plot code (see the README in the output folder). Skipped on --dry-run.
PRISTIONCHUS_REGION="${RESULTS}/pristionchus_2025/10_region_trajectories_ChrX_16130001-16535000"
if [[ " $* " == *" --dry-run "* ]]; then
  echo "Skipping region trajectory figures (--dry-run)."
else
  OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" Rscript "${PRISTIONCHUS_REGION}/run_figures.R" \
    --config "${CONFIGS}/pristionchus_2025_config.yaml" \
    --r-dir "${REPO_ROOT}/R" \
    --outdir "${PRISTIONCHUS_REGION}" \
    --chrom ChrX --start 16130001 --end 16535000 \
    --max-pcs 0
fi

# D_eff vs. recombination rate; D. melanogaster datasets only, since the Comeron
# map does not apply to D. simulans (Barghi et al. 2017 is therefore excluded).
bash "${SCRIPT_DIR}/recombination_correlation.sh" \
  --outdir "${RESULTS}/recombination_correlation" \
  --datasets "Martins2014=${RESULTS}/results_Martins2014,Tobler2014=${RESULTS}/results_Tobler2014"

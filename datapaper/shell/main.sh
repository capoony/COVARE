#!/usr/bin/env bash
# =============================================================================
# datapaper/shell/main.sh
#
# Entry point and guided tour for the DATA-PAPER analyses underlying
#
#   COVARE: a window-based framework for recovering latent evolutionary
#   trajectories from allele-frequency covariance
#
# This script DESCRIBES the empirical and simulation analyses that the data
# paper is built on and, on request, RUNS them. It does not duplicate any
# statistics itself: every step delegates to the scripts in
# datapaper/shell/EmpiricalAnalyses/ and datapaper/shell/simulations/, which
# in turn drive the core COVARE pipeline living one level up in the
# repository (shell/main.sh + R/ + config/).
#
# ----------------------------------------------------------------------------
# EMPIRICAL ANALYSES  (datapaper/shell/EmpiricalAnalyses/)
# ----------------------------------------------------------------------------
# The empirical component of the data paper uses ONE dataset:
#
#   Tobler et al. (2014) - D. melanogaster thermal-selection experiment:
#   three replicates each of hot (18-28 C) and cold (10-20 C) regimes,
#   derived from the same ancestral population, with shared generation-0
#   pools and sampling up to generation 33 (cold) / 58 (hot). Allele
#   frequencies are Pool-seq estimates (no individual genotypes).
#
# The dataset is analysed with the core COVARE pipeline (SNP-wise models +
# window-based local PCA on the same filtered variants; model
# Generation * Treatment + (1|Replicate)) and the effective dimensionality
# (D_eff) of the local allele-frequency covariance is related to the
# genomic linkage landscape:
#
#   run         one full pipeline run (stages 00-10) of Tobler 2014 from
#               datapaper/results/EmiricalAnalyses/config/tobler_2014_config.yaml
#   recomb      recombination_correlation.sh (Tobler 2014 only)
#               D_eff vs. the Comeron et al. (2012) D. melanogaster map in
#               100 kb NON-overlapping windows (one window = one map bin)
#   inversion   run_deff_vs_inversion_distance.R, run from
#               datapaper/results/EmiricalAnalyses/inversion_breakpoint_deff/:
#               D_eff around the six inversions scored by Kapun et al. (2014)
#               in these very populations (In(2L)t, In(2R)Ns, In(3L)P,
#               In(3R)Payne, In(3R)Mo, In(3R)C) - breakpoint-proximal (+/-250 kb)
#               vs local control (250 kb - 2 Mb), raw (Welch) and
#               recombination-adjusted (ANCOVA), BH-corrected per window
#               definition. Requires the parsed recombination map produced
#               by the 'recomb' target.
#
# Note: EmpiricalAnalyses/run_all_datasets.sh and PreparePristionchus.sh
# additionally bundle other datasets (Martins 2014, Pristionchus 2025,
# Barghi 2017) that are NOT part of this data paper; invoke that script
# directly if wanted.
#
# ----------------------------------------------------------------------------
# SIMULATION ANALYSES  (datapaper/shell/simulations/)
# ----------------------------------------------------------------------------
#   simpar      SimParSpace/ - SLiM forward-simulation parameter sweep with a
#               known selected locus (2-Mb region, beneficial allele from
#               standing variation). Fully crossed design: 4 selection
#               coefficients x 3 recombination rates x 3 initial allele
#               frequencies x 4 effective population sizes x 5/10
#               replicates = 288 conditions with ground truth. Each dataset
#               is analysed with the SNP-wise models and with COVARE (four
#               window scales + multiscale combination) and localization of
#               the causal region is scored (paper Fig. 4; parameter-pooling
#               audit: Supp. Fig. 3). Runners:
#                 Run_Parameter_Sweep.sh  (drives the whole sweep)
#                 Run_Simple_Simulations.sh + SimulateSelection_Simple.slim
#                 MergeSimulatedAFs.R     (per-condition AF + metadata)
#               Sweep outputs and downstream analyses live in
#                 datapaper/results/simulations/SimParSpace/
#                 (configs+pbs/, analysis_simple/, analysis_matched/)
#   simhap      SimHapDeff/ - exact-haplotype SLiM validation of D_eff:
#               simulate K known founder haplotype trajectories, run the
#               COVARE pipeline on them (PBS job array), then check whether
#               the recovered D_eff tracks the known (effective) number of
#               haplotype dimensions (analyze_deff_validation.R).
#               main.sh stages: 1 = SLiM + input build, 2 = COVARE via PBS
#               array, 3 = D_eff calibration analysis.
#
# ----------------------------------------------------------------------------
# PATH CONVENTIONS
# ----------------------------------------------------------------------------
#   DATAPAPER_ROOT  datapaper/            (data/, results/, doc/, shell/)
#   REPO_ROOT       the COVARE repository one level above datapaper/
#                   (shell/ core pipeline, R/, scripts/, config/)
# All paths below are derived from THIS script's location, so it can be
# invoked from any working directory. Absolute paths inside the dataset
# configs point into datapaper/data/ and datapaper/results/.
#
# Usage:
#   bash datapaper/shell/main.sh                 # print this description
#   bash datapaper/shell/main.sh --list          # short target list
#   bash datapaper/shell/main.sh empirical       # Tobler run + recomb + inversion
#   bash datapaper/shell/main.sh recomb          # D_eff ~ recombination only
#   bash datapaper/shell/main.sh inversion       # inversion breakpoints only
#   bash datapaper/shell/main.sh simpar          # 288-condition SLiM sweep
#   bash datapaper/shell/main.sh simhap          # D_eff haplotype validation
#   bash datapaper/shell/main.sh all             # empirical + simulations
#
# Options (forwarded where supported):
#   --dry-run          print the commands without executing them
#   --force            re-run completed pipeline stages
#   --install-deps     allow stage 00 to install missing R packages
#   --no-install-deps  fail fast if R packages are missing
#   --from-stage N     simhap: resume at stage N (1, 2 or 3)
#   -h, --help         show this description and exit
#
# Exit codes: 0 success, 1 usage/unknown target, >1 failed sub-analysis.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATAPAPER_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPO_ROOT="$(cd "${DATAPAPER_ROOT}/.." && pwd)"

# Key locations for the Tobler 2014 empirical analyses
RESULTS_EMP="${DATAPAPER_ROOT}/results/EmiricalAnalyses"
TOBLER_CONFIG="${RESULTS_EMP}/config/tobler_2014_config.yaml"
TOBLER_OUT="${RESULTS_EMP}/results_Tobler2014"
RECOMB_MAP="${RESULTS_EMP}/recombination_correlation/recombination_map_v6.tsv"
INVERSION_DIR="${RESULTS_EMP}/inversion_breakpoint_deff"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

usage() {
  local end=$(( $(grep -n '^set -euo' "${BASH_SOURCE[0]}" | head -n 1 | cut -d: -f1) - 1 ))
  sed -n "2,${end}p" "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

list_targets() {
  cat <<'EOF'
Targets:
  empirical   Tobler 2014 pipeline run + D_eff~recombination + inversion analysis
  recomb      D_eff vs. Comeron recombination-rate correlation (Tobler only)
  inversion   D_eff around the six inversion breakpoints (needs 'recomb' first)
  simpar      SimParSpace 288-condition SLiM sweep (localization benchmark)
  simhap      SimHapDeff exact-haplotype D_eff validation (3 stages)
  all         empirical + simpar + simhap

Options: --dry-run --force --install-deps --no-install-deps --from-stage N
EOF
}

# ----------------------------------------------------------------------------
# Argument parsing
# ----------------------------------------------------------------------------
TARGETS=()
DRY_RUN="false"
PASSTHRU=()      # flags understood by run_all_datasets.sh -> core main.sh
SIMHAP_ARGS=()   # flags understood by SimHapDeff/main.sh

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)   usage; exit 0 ;;
    --list)      list_targets; exit 0 ;;
    --dry-run)   DRY_RUN="true"; PASSTHRU+=("--dry-run"); SIMHAP_ARGS+=("--dry-run"); shift ;;
    --force|--install-deps|--no-install-deps)
                 PASSTHRU+=("$1"); shift ;;
    --from-stage)
                 SIMHAP_ARGS+=("$1" "$2"); shift 2 ;;
    empirical|recomb|inversion|simpar|simhap|all)
                 TARGETS+=("$1"); shift ;;
    *)           die "Unknown argument or target: $1  (use --help / --list)" ;;
  esac
done

# No target given -> describe the analyses (this header) and exit.
if [[ ${#TARGETS[@]} -eq 0 ]]; then
  usage
  exit 0
fi

# Expand 'all' and de-duplicate while preserving order.
EXPANDED=()
for t in "${TARGETS[@]}"; do
  if [[ "$t" == "all" ]]; then EXPANDED+=(empirical simpar simhap); else EXPANDED+=("$t"); fi
done
UNIQUE=()
for t in "${EXPANDED[@]}"; do
  skip="false"
  for u in "${UNIQUE[@]+"${UNIQUE[@]}"}"; do [[ "$u" == "$t" ]] && skip="true"; done
  [[ "${skip}" == "false" ]] && UNIQUE+=("$t")
done

[[ -f "${REPO_ROOT}/shell/main.sh" ]] || die "Core pipeline not found at ${REPO_ROOT}/shell/main.sh"
[[ -d "${DATAPAPER_ROOT}/results" ]]  || die "datapaper/results not found at ${DATAPAPER_ROOT}/results"

# ------------------------------------------------------------------------------
# Analysis steps (data-paper scope: Tobler 2014 only)
# ------------------------------------------------------------------------------
run_tobler_pipeline() {
  log "=== Empirical: Tobler 2014 pipeline run (core COVARE, stages 00-10) ==="
  bash "${REPO_ROOT}/shell/main.sh" --config "${TOBLER_CONFIG}" \
    ${PASSTHRU[@]+"${PASSTHRU[@]}"}
}

run_recomb() {
  log "=== D_eff vs. recombination-rate correlation (Tobler 2014, 100 kb windows) ==="
  if [[ "${DRY_RUN}" == "true" ]]; then
    log "[DRY-RUN] bash ${SCRIPT_DIR}/EmpiricalAnalyses/recombination_correlation.sh --datasets Tobler2014=${TOBLER_OUT}"
    return 0
  fi
  bash "${SCRIPT_DIR}/EmpiricalAnalyses/recombination_correlation.sh" \
    --datasets "Tobler2014=${TOBLER_OUT}"
}

run_inversion() {
  log "=== D_eff around inversion breakpoints (Tobler 2014; six Kapun et al. inversions) ==="
  if [[ ! -f "${RECOMB_MAP}" ]]; then
    log "ERROR: recombination map missing at ${RECOMB_MAP}"
    log "       Run the 'recomb' target first; it writes recombination_map_v6.tsv."
    return 1
  fi
  if [[ "${DRY_RUN}" == "true" ]]; then
    log "[DRY-RUN] Rscript ${INVERSION_DIR}/run_deff_vs_inversion_distance.R --breakpoints <datapaper/data/InversionBreakpoints> --recomb-map ${RECOMB_MAP} --dataset ${TOBLER_OUT} --outdir ${INVERSION_DIR}"
    return 0
  fi
  Rscript "${INVERSION_DIR}/run_deff_vs_inversion_distance.R" \
    --breakpoints "${DATAPAPER_ROOT}/data/InversionBreakpoints/inversions_breakpoints_v5v6.txt" \
    --recomb-map "${RECOMB_MAP}" \
    --dataset "${TOBLER_OUT}" \
    --outdir "${INVERSION_DIR}"
}

for t in "${UNIQUE[@]}"; do
  case "$t" in
    empirical)
      run_tobler_pipeline
      run_recomb
      run_inversion
      ;;
    recomb)
      run_recomb
      ;;
    inversion)
      run_inversion
      ;;
    simpar)
      log "=== SimParSpace: 288-condition SLiM parameter sweep (ground truth) ==="
      log "    Computationally heavy: 288 conditions x 5/10 replicates."
      if [[ "${DRY_RUN}" == "true" ]]; then
        log "[DRY-RUN] bash ${SCRIPT_DIR}/simulations/SimParSpace/Run_Parameter_Sweep.sh"
      else
        bash "${SCRIPT_DIR}/simulations/SimParSpace/Run_Parameter_Sweep.sh"
      fi
      ;;
    simhap)
      log "=== SimHapDeff: exact-haplotype D_eff validation ==="
      if [[ "${DRY_RUN}" == "true" ]]; then
        log "[DRY-RUN] bash ${SCRIPT_DIR}/simulations/SimHapDeff/main.sh --dry-run"
      else
        bash "${SCRIPT_DIR}/simulations/SimHapDeff/main.sh" \
          ${SIMHAP_ARGS[@]+"${SIMHAP_ARGS[@]}"}
      fi
      ;;
  esac
done

log "datapaper analyses finished: ${UNIQUE[*]}"

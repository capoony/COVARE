#!/bin/bash

# Neutral (null) E&R simulations for the COVARE false-positive analysis
# =====================================================================
# Generates N_DATASETS independent neutral datasets. Each dataset has two treatment
# groups ("control" and "selected"), BOTH evolving with s = 0 (NULL_MODE=T), with
# REPLICATES replicate populations per treatment, a 2-Mb chromosome, standing variation
# only, and sampling at generations 0, 25, 50, 75, 100.
#
# Design:
#   * All datasets start from the SAME founder (shared ancestry / identical generation 0).
#   * The evolution seed depends on DATASET_ID, Ne, REGIME and REPLICATE, so every
#     population, treatment and dataset evolves independently (see SimulateSelection_Simple.slim).
#   * Allele frequencies are merged with the existing MergeSimulatedAFs.R (unchanged), then
#     REF/ALT are stripped exactly as in shell/00b_preprocess_af_files.sh so COVARE can read them.
#   * Output is written to a separate tree; selection results are never touched.
#
# Usage (all settings are environment variables):
#   bash Run_Neutral_Simulations.sh
#   N_DATASETS=100 NE=1000 RECOMB_RATE=1e-8 REPLICATES=10 JOBS=4 MAX_PARALLEL=8 bash Run_Neutral_Simulations.sh
#
# Variables (defaults):
#   N_DATASETS=100      number of independent neutral datasets
#   START_DATASET=1     first dataset ID (use to extend/resume; finished datasets are skipped)
#   NE=1000             effective population size of the evolving populations
#   RECOMB_RATE=1e-8    recombination rate
#   REPLICATES=10       replicate populations per treatment
#   TARGET_AF=0.1       only used to pick a (neutral, unmodified) focal SNP; no effect on dynamics
#   JOBS=4              datasets processed concurrently
#   MAX_PARALLEL=8      SLiM runs concurrently inside one dataset
#   OUTROOT             output root (default: results/simulations/SimParSpace/neutral)
#   FOUNDER_DIR         directory with founder_Ne1000_burnin.txt (default: parameter_sweep/shared_founder)

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"   # .../datapaper
SIM_BASE="${PROJECT_ROOT}/results/simulations/SimParSpace"

N_DATASETS="${N_DATASETS:-100}"
START_DATASET="${START_DATASET:-1}"
NE="${NE:-1000}"
RECOMB_RATE="${RECOMB_RATE:-1e-8}"
REPLICATES="${REPLICATES:-10}"
TARGET_AF="${TARGET_AF:-0.1}"
JOBS="${JOBS:-4}"
MAX_PARALLEL="${MAX_PARALLEL:-8}"
OUTROOT="${OUTROOT:-${SIM_BASE}/neutral}"
FOUNDER_DIR="${FOUNDER_DIR:-${SIM_BASE}/parameter_sweep/shared_founder}"
RUN_SCRIPT="${SCRIPT_DIR}/Run_Simple_Simulations.sh"

FOUNDER_FILE="${FOUNDER_DIR}/founder_Ne1000_burnin.txt"
if [ ! -f "$FOUNDER_FILE" ]; then
    echo "ERROR: shared founder not found: $FOUNDER_FILE" >&2
    echo "       Create it first (e.g. via Run_Parameter_Sweep.sh) or set FOUNDER_DIR." >&2
    exit 1
fi

AF_NAME="AlleleFrequencies_Ne${NE}_control_selected.af.gz"
EXPECTED_COLS=$((2 + 2 * REPLICATES * 5))   # CHROM POS + (2 treatments x REPLICATES x 5 generations)
mkdir -p "$OUTROOT/logs" "$OUTROOT/af_clean"

echo "========================================================================="
echo "Neutral E&R simulations (NULL_MODE=T: s=0 in both treatments)"
echo "========================================================================="
echo "  Datasets:        ${START_DATASET}..$((START_DATASET + N_DATASETS - 1))"
echo "  Ne:              $NE"
echo "  Recomb. rate:    $RECOMB_RATE"
echo "  Replicates/trt:  $REPLICATES"
echo "  Founder:         $FOUNDER_FILE"
echo "  Output root:     $OUTROOT"
echo "  Concurrency:     $JOBS datasets x $MAX_PARALLEL SLiM runs"
echo "========================================================================="

run_dataset() {
    local id="$1"
    local tag; tag=$(printf "dataset_%03d" "$id")
    local dir="$OUTROOT/$tag"
    local clean_dir="$OUTROOT/af_clean/$tag"
    local clean="$clean_dir/$AF_NAME"
    local log="$OUTROOT/logs/${tag}.log"

    if [ -f "$clean" ]; then
        echo "[SKIP] $tag (already complete)"
        return 0
    fi

    rm -rf "$dir"; mkdir -p "$dir" "$clean_dir"
    echo "[START] $tag"

    NULL_MODE=T DATASET_ID="$id" OUTDIR="$dir" FOUNDER_DIR="$FOUNDER_DIR" \
    REPLICATES="$REPLICATES" MAX_PARALLEL="$MAX_PARALLEL" \
        bash "$RUN_SCRIPT" 0 "$RECOMB_RATE" "$TARGET_AF" "$NE" > "$log" 2>&1
    local rc=$?

    # Sanity checks: merged matrix exists, has all samples, and no beneficial SNP was written
    if [ $rc -ne 0 ] || [ ! -f "$dir/$AF_NAME" ]; then
        echo "[FAIL]  $tag (see $log)"; return 1
    fi
    local ncol; ncol=$(zcat "$dir/$AF_NAME" | head -1 | awk -F'\t' '{print NF - 2}')   # minus REF, ALT
    if [ "$ncol" -ne "$EXPECTED_COLS" ]; then
        echo "[FAIL]  $tag: $ncol columns, expected $EXPECTED_COLS (some SLiM runs failed; see $log)"; return 1
    fi
    if ls "$dir"/*_beneficial_SNP.txt >/dev/null 2>&1; then
        echo "[FAIL]  $tag: beneficial-SNP file present in NULL_MODE (bug)"; return 1
    fi

    # Strip REF/ALT (COVARE reads them as sample columns otherwise); same as 00b_preprocess_af_files.sh
    zcat "$dir/$AF_NAME" | cut --complement -f3,4 | gzip -c > "${clean}.tmp" && mv "${clean}.tmp" "$clean"
    echo "[OK]    $tag"
}

n_ok=0; n_fail=0
running=0
pids=()
for id in $(seq "$START_DATASET" $((START_DATASET + N_DATASETS - 1))); do
    run_dataset "$id" &
    running=$((running + 1))
    if [ "$running" -ge "$JOBS" ]; then
        wait -n; running=$((running - 1))
    fi
done
wait

n_done=$(ls "$OUTROOT"/af_clean/dataset_*/"$AF_NAME" 2>/dev/null | wc -l)
echo "========================================================================="
echo "Complete cleaned datasets in $OUTROOT/af_clean: $n_done"
echo "Requested: $N_DATASETS (IDs ${START_DATASET}..$((START_DATASET + N_DATASETS - 1)))"
echo "========================================================================="

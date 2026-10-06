#!/bin/bash

# Simplified SLiM Experimental Evolution Pipeline
# ===============================================
# Simulates experimental evolution with a single beneficial SNP from standing variation
#
# Key Features:
#   - Standing variation only (no new mutations during evolution)
#   - Single beneficial SNP selected from founder population center region
#   - Identical starting frequencies across all replicates (generation 0 sampled before Ne subsampling)
#   - Parallel execution (up to 8 concurrent simulations)
#   - Tracks fixations and handles genetic drift properly
#
# Usage: bash Run_Simple_Simulations.sh [SELECTION_COEFF] [RECOMB_RATE] [TARGET_AF] [NE_VALUES]
#   SELECTION_COEFF: Selection coefficient (default: 0.05)
#   RECOMB_RATE: Recombination rate (default: 1e-8)
#   TARGET_AF: Target allele frequency for beneficial SNP (default: 0.1)
#   NE_VALUES: Comma-separated Ne values (default: 10,100,1000)
#
# Examples:
#   bash Run_Simple_Simulations.sh                    # Use all defaults
#   bash Run_Simple_Simulations.sh 0.1                # Strong selection
#   bash Run_Simple_Simulations.sh 0.01 2e-8          # Weak selection, high recombination
#   bash Run_Simple_Simulations.sh 0.05 1e-8 0.2      # Default s, r; AF=0.2
#   bash Run_Simple_Simulations.sh 0.05 1e-8 0.1 100,1000  # Only Ne=100,1000

set -e  # Exit on error

# Activate SLiM conda environment
source /opt/anaconda3/etc/profile.d/conda.sh
conda activate slim_5.1

# Configuration (paths derived from this script's location → portable)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
OUTDIR="${PROJECT_ROOT}/results/simulations/SimParSpace/parameter_sweep"
SLIM_SCRIPT="${SCRIPT_DIR}/SimulateSelection_Simple.slim"
MERGE_SCRIPT="${SCRIPT_DIR}/MergeSimulatedAFs.R"

# Simulation parameters (can be overridden by command-line arguments)
FOUNDER_NE=1000
SELECTION_COEFF=${1:-0.05}    # Default 0.05, or first argument
RECOMB_RATE=${2:-1e-8}         # Default 1e-8, or second argument
TARGET_AF=${3:-0.1}            # Default 0.1, or third argument

# Parse Ne values (comma-separated)
if [ -n "$4" ]; then
    IFS=',' read -r -a NE_VALUES <<< "$4"
else
    NE_VALUES=(100 500 1000 5000)
fi

REPLICATES=10

# Create output directory
mkdir -p "$OUTDIR"

echo "========================================================================="
echo "Simplified SLiM Experimental Evolution Pipeline"
echo "========================================================================="
echo "PARAMETERS:"
echo "  Output directory: $OUTDIR"
echo "  Founder Ne: $FOUNDER_NE"
echo "  Burn-in: 10,000 generations"
echo "  Chromosome: 2 Mb"
echo "  Recombination rate: $RECOMB_RATE"
echo "  Selection coefficient: $SELECTION_COEFF"
echo "  Target beneficial SNP frequency: $TARGET_AF"
echo "  Ne values: ${NE_VALUES[@]}"
echo "  Replicates per Ne: $REPLICATES"
echo "========================================================================="
echo

# Phase 1: Create founder population (if needed)
FOUNDER_FILE="$OUTDIR/founder_Ne${FOUNDER_NE}_burnin.txt"

if [ -f "$FOUNDER_FILE" ]; then
    echo "Phase 1: FOUNDER EXISTS"
    echo "  Using existing founder: $FOUNDER_FILE"
    ls -lh "$FOUNDER_FILE"
else
    echo "Phase 1: CREATING FOUNDER"
    echo "  Running burn-in with Ne=$FOUNDER_NE for 10,000 generations..."
    echo "  This may take a few minutes..."
    
    conda run -n slim_5.1 slim \
        -d REPLICATE=0 \
        -d RECOMB_RATE=$RECOMB_RATE \
        -d "OUTDIR='$OUTDIR'" \
        "$SLIM_SCRIPT"
    
    if [ -f "$FOUNDER_FILE" ]; then
        echo "  ✓ Founder created successfully"
        ls -lh "$FOUNDER_FILE"
    else
        echo "  ✗ FAILED to create founder"
        exit 1
    fi
fi

echo
echo "========================================================================="
echo "Phase 2: RUNNING SELECTION EXPERIMENTS"
echo "========================================================================="

# Count total simulations
total_sims=$((${#NE_VALUES[@]} * 2 * REPLICATES))
current_sim=0
failed_sims=0

echo "Total simulations to run: $total_sims"
echo "  (${#NE_VALUES[@]} Ne values × 2 regimes × $REPLICATES replicates)"
echo

# Create temporary directory for tracking
TMP_DIR="$OUTDIR/tmp_parallel"
mkdir -p "$TMP_DIR"
rm -f "$TMP_DIR"/*.status 2>/dev/null

# Function to run a single simulation
run_simulation() {
    local ne=$1
    local regime=$2
    local rep=$3
    local sim_id=$4
    local total=$5
    
    echo "[$sim_id/$total] Running: Ne=$ne, regime=$regime, rep=$rep"
    
    if conda run -n slim_5.1 slim \
        -d NE=$ne \
        -d "REGIME='$regime'" \
        -d REPLICATE=$rep \
        -d RECOMB_RATE=$RECOMB_RATE \
        -d SELECTION_COEFF=$SELECTION_COEFF \
        -d TARGET_AF=$TARGET_AF \
        -d "OUTDIR='$OUTDIR'" \
        "$SLIM_SCRIPT" > /dev/null 2>&1; then
        echo "  ✓ Complete: Ne=$ne, regime=$regime, rep=$rep"
        echo "success" > "$TMP_DIR/${sim_id}.status"
    else
        echo "  ✗ FAILED: Ne=$ne, regime=$regime, rep=$rep"
        echo "failed" > "$TMP_DIR/${sim_id}.status"
    fi
}

export -f run_simulation
export OUTDIR SLIM_SCRIPT RECOMB_RATE SELECTION_COEFF TARGET_AF

# Run simulations in parallel (max 8 at a time)
MAX_PARALLEL=8
echo "Running up to $MAX_PARALLEL simulations in parallel..."
echo

current_sim=0
for ne in "${NE_VALUES[@]}"; do
    for regime in "control" "selected"; do
        for rep in $(seq 1 $REPLICATES); do
            current_sim=$((current_sim + 1))
            
            # Run in background
            run_simulation $ne $regime $rep $current_sim $total_sims &
            
            # Limit concurrent processes
            while [ $(jobs -r | wc -l) -ge $MAX_PARALLEL ]; do
                sleep 0.5
            done
        done
    done
done

# Wait for all background jobs to complete
echo
echo "Waiting for all simulations to complete..."
wait

# Count successes and failures
failed_sims=$(grep -l "failed" "$TMP_DIR"/*.status 2>/dev/null | wc -l)
rm -rf "$TMP_DIR"

echo
echo "Phase 2 complete!"
echo "  Successful: $((total_sims - failed_sims))/$total_sims"
if [ $failed_sims -gt 0 ]; then
    echo "  Failed: $failed_sims"
fi

# Check output files
echo
echo "Checking output files..."
n_generation_files=$(ls "$OUTDIR"/*_generation_*.txt 2>/dev/null | wc -l)
n_beneficial_files=$(ls "$OUTDIR"/*_beneficial_SNP.txt 2>/dev/null | wc -l)
n_fixation_files=$(ls "$OUTDIR"/*_fixations.txt 2>/dev/null | wc -l)

expected_gen_files=$((total_sims * 5))  # 5 timepoints per simulation
expected_beneficial=$((${#NE_VALUES[@]} * REPLICATES))  # Only selected regime
expected_fixations=$total_sims

echo "  Generation files: $n_generation_files (expected: $expected_gen_files)"
echo "  Beneficial SNP files: $n_beneficial_files (expected: $expected_beneficial)"
echo "  Fixation files: $n_fixation_files (expected: $expected_fixations)"

# Phase 3: Merge into allele frequency matrices
echo
echo "========================================================================="
echo "Phase 3: MERGING ALLELE FREQUENCY DATA"
echo "========================================================================="
echo "Note: Using OMP_NUM_THREADS=1 to avoid data.table memory corruption"
echo

merge_count=0
for ne in "${NE_VALUES[@]}"; do
    output_file="$OUTDIR/AlleleFrequencies_Ne${ne}_control_selected.af.gz"
    
    echo "Merging Ne$ne (control + selected)..."
    
    # Use OMP_NUM_THREADS=1 to avoid data.table realloc() segfault with large datasets
    # This prevents memory corruption when pivoting ~8M rows (83K SNPs × 100 samples)
    if OMP_NUM_THREADS=1 Rscript "$MERGE_SCRIPT" \
        "$OUTDIR" \
        "$output_file" \
        "(_Ne${ne}_rep.*_generation_.*\\.txt$)" \
        "(control|selected)" 2>&1 | grep -E "(Found|Applied|Done|✓|✗)"; then
        echo "  ✓ Created: $output_file"
        merge_count=$((merge_count + 1))
    else
        echo "  ✗ FAILED to create Ne$ne matrix"
    fi
    echo
done

# Cleanup: Remove individual generation files after successful merge
if [ $merge_count -eq ${#NE_VALUES[@]} ]; then
    echo "========================================================================="
    echo "CLEANUP: Removing intermediate files"
    echo "========================================================================="
    n_gen_files=$(ls "$OUTDIR"/*_generation_*.txt 2>/dev/null | wc -l)
    n_fix_files=$(ls "$OUTDIR"/*_fixations.txt 2>/dev/null | wc -l)
    echo "Removing $n_gen_files generation files and $n_fix_files fixation files..."
    echo "(All data preserved in merged matrices)"
    rm -f "$OUTDIR"/*_generation_*.txt
    rm -f "$OUTDIR"/*_fixations.txt
    echo "  ✓ Cleanup complete"
    echo
fi

echo "========================================================================="
echo "PIPELINE COMPLETE!"
echo "========================================================================="
echo "Summary:"
echo "  Simulations run: $total_sims"
echo "  Simulations failed: $failed_sims"
echo "  Merged matrices created: $merge_count/${#NE_VALUES[@]}"
echo
echo "Final output files in: $OUTDIR"
echo "  - founder_Ne${FOUNDER_NE}_burnin.txt (founder population)"
echo "  - *_beneficial_SNP.txt (selected SNP info)"
echo "  - AlleleFrequencies_Ne*_control_selected.af.gz (merged matrices)"
echo
echo "Note: Generation and fixation files removed to save disk space"
echo "      All data preserved in merged .af.gz matrices"
echo "========================================================================="

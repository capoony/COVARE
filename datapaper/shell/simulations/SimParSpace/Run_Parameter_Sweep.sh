#!/bin/bash

# Parameter Sweep for SLiM Simulations
# =====================================
# Tests combinations of selection coefficients, recombination rates, and starting allele frequencies
# with Ne values: 100, 500, 1000, 5000
#
# Usage: bash Run_Parameter_Sweep.sh
#
# This will create separate output directories for each parameter combination:
#   results/parameter_sweep/s{s}_r{r}_af{af}/

set -e

# Base output directory (derived from this script's location → portable)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
BASE_OUTDIR="${PROJECT_ROOT}/results/simulations/SimParSpace/parameter_sweep"
RUN_SCRIPT="$SCRIPT_DIR/Run_Simple_Simulations.sh"

# Shared founder directory - all simulations will use this
SHARED_FOUNDER_DIR="$BASE_OUTDIR/shared_founder"
FOUNDER_FILE="$SHARED_FOUNDER_DIR/founder_Ne1000_burnin.txt"

# Parameter values to test
SELECTION_COEFFS=(0.005 0.01 0.05 0.1)
RECOMB_RATES=(1e-6 1e-7 1e-8)
STARTING_AFS=(0.05 0.1 0.3)
NE_VALUES="100,500,1000,5000"

# Parallelization settings
# Each combination uses 8 cores internally
# With 150 cores total, we can run ~18 combinations in parallel
MAX_PARALLEL=18

# Create base output directory
mkdir -p "$BASE_OUTDIR"
mkdir -p "$SHARED_FOUNDER_DIR"

# Create shared founder population if it doesn't exist
if [ ! -f "$FOUNDER_FILE" ]; then
    echo "========================================================================="
    echo "CREATING SHARED FOUNDER POPULATION"
    echo "========================================================================="
    echo "All parameter combinations will use this founder"
    echo "Output: $FOUNDER_FILE"
    echo
    
    # Run just the founder creation phase directly with SLiM
    # This creates a population with Ne=1000, mutation rate=1.25e-6, for 10k generations
    conda run -n slim_5.1 slim \
        -d REPLICATE=0 \
        -d NE=1000 \
        -d S=0.05 \
        -d RECOMB=1e-8 \
        -d STARTING_AF=0.1 \
        -d OUTDIR="\"$SHARED_FOUNDER_DIR\"" \
        scripts/SimulateSelection_Simple.slim > /dev/null 2>&1
    
    # The founder file is created at generation 10000 (end of burn-in)
    # Wait a bit for it to be written
    sleep 2
    
    if [ -f "$FOUNDER_FILE" ]; then
        echo "  ✓ Founder created successfully"
        ls -lh "$FOUNDER_FILE"
    else
        echo "  ✗ FAILED to create founder"
        echo "  Check if SLiM is installed and accessible"
        exit 1
    fi
    echo
else
    echo "========================================================================="
    echo "USING EXISTING SHARED FOUNDER"
    echo "========================================================================="
    echo "Founder file: $FOUNDER_FILE"
    ls -lh "$FOUNDER_FILE"
    echo
fi

# Calculate total combinations
total_combos=$((${#SELECTION_COEFFS[@]} * ${#RECOMB_RATES[@]} * ${#STARTING_AFS[@]}))
current_combo=0

echo "========================================================================="
echo "PARAMETER SWEEP: SLiM Experimental Evolution"
echo "========================================================================="
echo "Testing:"
echo "  Selection coefficients: ${SELECTION_COEFFS[*]}"
echo "  Recombination rates: ${RECOMB_RATES[*]}"
echo "  Starting allele frequencies: ${STARTING_AFS[*]}"
echo "  Ne values: $NE_VALUES"
echo "  Total combinations: $total_combos"
echo "  Parallel jobs: $MAX_PARALLEL"
echo "  Total cores used: ~$((MAX_PARALLEL * 8))"
echo "========================================================================="
echo

# Loop through all parameter combinations
for s in "${SELECTION_COEFFS[@]}"; do
    for r in "${RECOMB_RATES[@]}"; do
        for af in "${STARTING_AFS[@]}"; do
            # Wait if we've reached max parallel jobs
            while [ $(jobs -r | wc -l) -ge $MAX_PARALLEL ]; do
                sleep 1
            done
            
            current_combo=$((current_combo + 1))
            
            # Create output directory name (replace scientific notation)
            s_str=$(echo $s | sed 's/\.//g')  # 0.05 -> 005
            r_str=$(echo $r | sed 's/e-0/e-/; s/\.//g; s/e-/e/')  # 1e-8 -> 1e8
            af_str=$(echo $af | sed 's/\.//g')  # 0.1 -> 01
            
            output_dir="$BASE_OUTDIR/s${s_str}_r${r_str}_af${af_str}"
            
            # Create output directory and symlink founder
            mkdir -p "$output_dir"
            burnin_file="$output_dir/founder_Ne1000_burnin.txt"
            if [ ! -L "$burnin_file" ] && [ ! -f "$burnin_file" ]; then
                ln -s "$FOUNDER_FILE" "$burnin_file"
            fi
            
            echo "========================================================================="
            echo "[$current_combo/$total_combos] Starting: s=$s, r=$r, AF=$af"
            echo "========================================================================="
            echo "Output directory: $output_dir"
            echo "Running jobs: $(jobs -r | wc -l)/$MAX_PARALLEL"
            echo
            
            # Run in background
            (
                # Temporarily modify the Run_Simple_Simulations.sh OUTDIR
                temp_script="/tmp/run_sim_temp_${current_combo}_$$.sh"
                sed "s|OUTDIR=\".*SimParSpace/parameter_sweep\"|OUTDIR=\"$output_dir\"|" "$RUN_SCRIPT" > "$temp_script"
                chmod +x "$temp_script"
                
                # Run the simulation
                if bash "$temp_script" "$s" "$r" "$af" "$NE_VALUES" > "$output_dir.log" 2>&1; then
                    echo "  ✓ Completed: s=$s, r=$r, AF=$af"
                else
                    echo "  ✗ FAILED: s=$s, r=$r, AF=$af"
                fi
                
                rm -f "$temp_script"
            ) &
            
            # Small delay to avoid overwhelming the system
            sleep 0.5
        done
    done
done

# Wait for all background jobs to complete
echo
echo "Waiting for all parameter combinations to complete..."
wait

echo "========================================================================="
echo "PARAMETER SWEEP COMPLETE!"
echo "========================================================================="
echo "Total combinations run: $total_combos"
echo "Results in: $BASE_OUTDIR"
echo
echo "Directory structure:"
echo "  parameter_sweep/"
for s in "${SELECTION_COEFFS[@]}"; do
    for r in "${RECOMB_RATES[@]}"; do
        for af in "${STARTING_AFS[@]}"; do
            s_str=$(echo $s | sed 's/\.//g')
            r_str=$(echo $r | sed 's/e-0/e-/; s/\.//g; s/e-/e/')
            af_str=$(echo $af | sed 's/\.//g')
            echo "    - s${s_str}_r${r_str}_af${af_str}/"
        done
    done
done
echo "========================================================================="

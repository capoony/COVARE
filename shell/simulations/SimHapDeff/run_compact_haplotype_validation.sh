#!/usr/bin/env bash
set -euo pipefail

# Compact, publication-grade validation sweep for HaplotypePCA D_eff.
# Usage:
#   bash run_compact_haplotype_validation.sh /path/to/results
#
# Core question: does D_eff recover the true effective number of dominant
# selected founder haplotypes K_eff?

OUTDIR="${1:-./haplotype_validation_results}"
SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/SimulateSelection_ExactHaplotypes.slim"
mkdir -p "$OUTDIR"

run_founder() {
    source /opt/anaconda3/etc/profile.d/conda.sh
    conda activate slim_5.1

    local r="$1"
    # Convert to SLiM scientific-notation filename format (1e-8 -> 1.0e-08)
    local r_slim=$(LC_ALL=C printf "%.1e" "$r")
    local founder_file="$OUTDIR/founder_Ne1000_r${r_slim}_burnin.txt"
    
    # Skip if founder already exists
    if [[ -f "$founder_file" ]]; then
        echo "Founder already exists: $founder_file (skipping)"
        conda deactivate
        return 0
    fi
    
    echo "Creating founder with recombination rate $r..."
    slim \
      -d REPLICATE=0 \
      -d RECOMB_RATE="$r" \
      -d "OUTDIR=\"$OUTDIR\"" \
      "$SCRIPT"

    conda deactivate
}

run_condition() {
    source /opt/anaconda3/etc/profile.d/conda.sh
    conda activate slim_5.1

    local label="$1" s="$2" r="$3" af="$4" reps="$5"
    echo "=== $label: s=$s r=$r AF=$af reps/K=$reps ==="
    for K in 1 2 4 8; do
        for REP in $(seq 1 "$reps"); do
            # Keep tree sequences only for replicate 1 of each K. This gives
            # ancestry-validation examples without creating hundreds of trees.
            if [[ "$REP" -eq 1 ]]; then TREES=T; else TREES=F; fi

            slim \
              -d 'MODE="haplotypes"' \
              -d 'REGIME="selected"' \
              -d N_TRAJ="$K" \
              -d NE=1000 \
              -d TARGET_AF="$af" \
              -d SELECTION_COEFF="$s" \
              -d RECOMB_RATE="$r" \
              -d REPLICATE="$REP" \
              -d OUTPUT_TREES="$TREES" \
              -d "OUTDIR=\"$OUTDIR\"" \
              "$SCRIPT"
        done
    done

    conda deactivate
}

# Burn-ins: only two are needed because weak-selection and low-AF conditions
# share the same neutral founder/LD regime as the baseline.
run_founder 1e-8
run_founder 1e-7

# 1) Main calibration: 4 K values x 20 replicates = 80 runs.
run_condition baseline       0.05 1e-8 0.10 20

# 2) Robustness to weaker selection: 40 runs.
run_condition weak_selection 0.01 1e-8 0.10 10

# 3) Robustness to faster recombination: 40 runs.
run_condition high_recomb    0.05 1e-7 0.10 10

# 4) Robustness to lower starting frequency: 40 runs.
# With Ne=1000 and AF=0.02 there are 40 selected chromosome copies, still
# exactly divisible among K=1,2,4,8 (40,20,10,5 copies per founder haplotype).
run_condition low_start_AF   0.05 1e-8 0.02 10


# Build exact HaplotypePCA inputs per condition:
#   AF:       CHROM POS SNP_ID Sample1 Sample2 ...
#   metadata: Sample Generation Treatment Replicate [plus truth parameters]
PYTHON_BIN="${PYTHON_BIN:-python3}"
BUILDER="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/build_haplotypepca_inputs.py"
"$PYTHON_BIN" "$BUILDER" "$OUTDIR"

cat <<EOF
Done.
Core evolutionary runs: 200
Founder burn-ins: 2
Tree-sequence recording: replicate 1 only within each K/condition.
Results: $OUTDIR
HaplotypePCA inputs: $OUTDIR/HaplotypePCA_input
Each *.AF.tsv + matching *.metadata.tsv can be referenced directly from a HaplotypePCA YAML config.
EOF

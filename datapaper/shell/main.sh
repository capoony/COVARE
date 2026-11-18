#!/usr/bin/env bash
# ==============================================================================
# datapaper/shell/main.sh
#
# The analyses used in the data paper, in the order they are run.
# This script only PRINTS the three commands. It runs nothing.
# Copy and run each command yourself, one at a time.
#
#   1. Tobler 2014 empirical analysis (COVARE, core pipeline)
#   2. Recombination-rate correlation of D_eff (Tobler 2014)
#   3. D_eff around inversion breakpoints (Tobler 2014; needs step 2)
#   4. Neutral simulation analysis (calibration)
# ==============================================================================

PROJECT=/media/inter/mkapun/projects/HaplotypePCA
DP=$PROJECT/datapaper
SHELL_DIR=$DP/shell
EA=$DP/results/EmiricalAnalyses

echo "# 1. Tobler 2014 empirical analysis"
echo "bash $PROJECT/shell/main.sh --config $EA/config/tobler_2014_config.yaml --install-deps"
echo
echo "# 2. Recombination-rate correlation (after step 1)"
echo "bash $SHELL_DIR/EmpiricalAnalyses/recombination_correlation.sh --datasets Tobler2014=$EA/results_Tobler2014"
echo
echo "# 3. D_eff around inversion breakpoints (after step 2)"
echo "Rscript $EA/inversion_breakpoint_deff/run_deff_vs_inversion_distance.R \\"
echo "  --breakpoints $DP/data/InversionBreakpoints/inversions_breakpoints_v5v6.txt \\"
echo "  --recomb-map $EA/recombination_correlation/recombination_map_v6.tsv \\"
echo "  --dataset $EA/results_Tobler2014 \\"
echo "  --outdir $EA/inversion_breakpoint_deff"
echo
echo "# 4. Neutral simulation analysis (read the workflow file first)"
echo "bash $SHELL_DIR/simulations/SimParSpace/run_neutral_full_workflow.sh"

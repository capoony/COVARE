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
#   3. Neutral simulation analysis (calibration)
# ==============================================================================

PROJECT=/media/inter/mkapun/projects/HaplotypePCA
DP=$PROJECT/datapaper
SHELL_DIR=$DP/shell

echo "# 1. Tobler 2014 empirical analysis"
echo "bash $PROJECT/shell/main.sh --config $DP/results/EmiricalAnalyses/config/tobler_2014_config.yaml --install-deps"
echo
echo "# 2. Recombination-rate correlation (after step 1)"
echo "bash $SHELL_DIR/EmpiricalAnalyses/recombination_correlation.sh --datasets Tobler2014=$DP/results/EmiricalAnalyses/results_Tobler2014"
echo
echo "# 3. Neutral simulation analysis (read the workflow file first)"
echo "bash $SHELL_DIR/simulations/SimParSpace/run_neutral_full_workflow.sh"

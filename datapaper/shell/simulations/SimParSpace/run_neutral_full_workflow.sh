#!/usr/bin/env bash
# ==============================================================================
# run_neutral_full_workflow.sh
#
# The neutral COVARE calibration, from simulation to final figures, written as a
# plain list of commands in the order they are run.
#
# HOW TO READ THIS FILE
#   Each step has a comment above it saying what it does.
#   Lines starting with "# RUN:" are the heavy steps (SLiM simulation and COVARE
#   fitting). They are commented out on purpose. To run one, copy the command
#   and run it yourself. Nothing here starts a long job by accident.
#   All other lines are cheap and safe to run.
#
# Run it with:   bash run_neutral_full_workflow.sh
# ==============================================================================

set -euo pipefail

# Project paths. Every other path is built from these.
PROJECT=/media/inter/mkapun/projects/HaplotypePCA
DP=$PROJECT/datapaper
SHELL_DIR=$DP/shell/simulations/SimParSpace
SIM=$DP/results/simulations/SimParSpace
NEU=$SIM/neutral
NV=$SIM/neutral_validation

# ------------------------------------------------------------------------------
# STEP 1. Shared ancestral population (founder).
# SLiM burn-in: 10,000 generations at Ne = 1,000, theta = 0.005.
# Every neutral dataset starts from this file.
# RUN:  bash $SHELL_DIR/Run_Parameter_Sweep.sh
# ------------------------------------------------------------------------------
echo "STEP 1: founder file"
ls -l "$SIM/parameter_sweep/shared_founder/founder_Ne1000_burnin.txt"

# ------------------------------------------------------------------------------
# STEP 2. Simulate 100 neutral datasets.
# Each dataset has two treatments, both neutral (s = 0), with 10 replicates
# each, sampled at generations 0, 25, 50, 75 and 100. Ne = 1000, r = 1e-8.
# Output: $NEU/af_clean/dataset_NNN/   (REF and ALT already removed)
# RUN:
# N_DATASETS=100 NE=1000 RECOMB_RATE=1e-8 REPLICATES=10 JOBS=4 MAX_PARALLEL=8 \
#   bash $SHELL_DIR/Run_Neutral_Simulations.sh
# ------------------------------------------------------------------------------
echo "STEP 2: neutral datasets with cleaned allele frequencies"
ls -d "$NEU"/af_clean/dataset_* | wc -l

# ------------------------------------------------------------------------------
# STEP 3. Metadata with the scaled generation, GenScaled = Generation / 100.
# Used by every COVARE run below. Already written.
# ------------------------------------------------------------------------------
echo "STEP 3: metadata file"
ls -l "$SIM/shell/metadata_rslope/metadata_10rep_rslope.csv"

# ------------------------------------------------------------------------------
# STEP 4. Fixed random subset of 3,000 SNPs for the SNP-wise analysis.
# Candidates: mean generation-0 frequency between 0.05 and 0.95.
# Drawn once with seed 20260101 and used for every dataset. Already written.
# RUN:  SNP_SUBSET=3000 Rscript $SHELL_DIR/Generate_Neutral_Configs.R 4 50
# ------------------------------------------------------------------------------
echo "STEP 4: 3,000-SNP subsets"
ls -d "$NEU"/af_snpsub/dataset_* | wc -l

# ------------------------------------------------------------------------------
# STEP 5. SNP-wise analysis (binomial GLMM) on the 3,000-SNP subset.
# Configs already exist in $NEU/configs_rslope_snpsub/.
# RUN (long, one dataset after another):
# for c in $NEU/configs_rslope_snpsub/config_dataset_*.yaml; do
#   bash $PROJECT/shell/main.sh --config "$c" --install-deps
# done
# ------------------------------------------------------------------------------
echo "STEP 5: SNP-wise results present"
ls -d "$NEU"/covare_results_rslope_snpsub/dataset_*/02_snp_models 2>/dev/null | wc -l

# ------------------------------------------------------------------------------
# STEP 6. Window (PC-score) analysis on all SNPs.
# The PCA and window stages were run earlier. The PC-model and multiple-testing
# stages (06 and 07) were re-run under the revised rules.
# RUN the revised-rule re-run (long; skips datasets already finished):
# bash $SHELL_DIR/Run_Window_Rules_Rerun.sh
# ------------------------------------------------------------------------------
echo "STEP 6: window results under the revised rules"
ls -d "$NEU"/covare_results_rslope_newrules/dataset_*/06_multiple_testing 2>/dev/null | wc -l

# ------------------------------------------------------------------------------
# STEP 7. Full-SNP check on the first 20 datasets (100 CPUs per job, PBS).
# Configs are in $SIM/consistent_full_snp/neutral/configs.
# RUN:
# FULLSNP_MANIFEST=$SIM/consistent_full_snp/neutral/run_manifest.csv \
# FULLSNP_STATUS=$SIM/consistent_full_snp/status_fullsnp \
#   qsub -N covare_fullsnp -J 1-20 -l select=1:ncpus=100:mem=200gb \
#        -l walltime=72:00:00 -j oe $SHELL_DIR/pbs_run_one_fullsnp.sh
# ------------------------------------------------------------------------------
echo "STEP 7: full-SNP results present (out of 20)"
ls -d "$SIM"/consistent_full_snp/neutral/results/dataset_*/02_snp_models 2>/dev/null | wc -l

# ------------------------------------------------------------------------------
# STEP 8. Neutral-validation folder: symbolic links to the results above.
# ------------------------------------------------------------------------------
echo "STEP 8: neutral-validation folder"
ls -l "$NV"

# ------------------------------------------------------------------------------
# STEP 9. Manifest: one row per dataset and analysis (240 rows).
# ------------------------------------------------------------------------------
python3 "$NV/scripts/build_manifest.py"

# ------------------------------------------------------------------------------
# STEP 10. Summaries and figures: manuscript_summary.tsv, per_dataset_summary.tsv,
# FigureA_QQ and FigureB_FPR. Uses the family-wide correction.
# ------------------------------------------------------------------------------
/usr/bin/Rscript "$NV/scripts/build_neutral_validation.R"

# ------------------------------------------------------------------------------
# STEP 11. Full-SNP calibration for the 20 datasets.
# ------------------------------------------------------------------------------
python3 "$NV/scripts/calibrate_fullsnp20.py"

# ------------------------------------------------------------------------------
# STEP 12. Regression test: family-wide BH gives 5/100; per-stratum gives 47/100.
# ------------------------------------------------------------------------------
/usr/bin/Rscript "$PROJECT/R/tests/test_familywide_bh.R"

echo "Workflow finished."

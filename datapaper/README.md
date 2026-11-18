# COVARE data paper: materials, analyses and guide

This folder contains the code, configurations and results behind the
analyses of the manuscript:

> **COVARE: COVariance of Allelic REsponses — detecting evolutionary responses
> through allele-frequency covariance within genomic windows** (Kapun)

The core pipeline is in the repository root (`shell/`, `R/`, `config/`) and is
documented in the repository `README.md`. This folder only contains the
manuscript analyses and their inputs and outputs.

## 1. Layout

```
datapaper/
├── data/                        # input datasets and reference files
│   ├── Tobler_2014/             #   thermal-selection Pool-seq AF/depth/metadata
│   │                            #   (THE empirical dataset of the data paper)
│   ├── InversionBreakpoints/    #   inversions_breakpoints_v5v6.txt (DrosEU, dm6)
│   └── RecombinationMap/        #   Comeron et al. (2012) map (downloaded on
│                                #   first use by recombination_correlation.sh)
├── results/                     # pipeline outputs and downstream analyses
│   ├── EmiricalAnalyses/
│   │   ├── config/              #   tobler_2014_config.yaml
│   │   ├── results_Tobler2014/  #   full stage 00-10 output of the Tobler run
│   │   ├── recombination_correlation/  # D_eff ~ recombination; parsed map
│   │   │                        #   (recombination_map_v6.tsv) for the inversions
│   │   └── inversion_breakpoint_deff/  # D_eff around inversion breakpoints
│   └── simulations/
│       └── SimParSpace/         #   neutral calibration (100 datasets) outputs
├── doc/                         # manuscript drafts (git-ignored)
└── shell/                       # runnable entry points for the analyses
    ├── main.sh                  #   prints the three analyses in order
    ├── EmpiricalAnalyses/       #   recombination_correlation.sh
    └── simulations/SimParSpace/ #   neutral simulation workflow
```

## 2. The analyses in the manuscript

### 2.1 Empirical: Tobler et al. (2014) thermal-selection data

Pool-seq data of *D. melanogaster* replicate populations from the hot (18–28 °C)
and cold (10–20 °C) thermal regimes of Tobler et al. (2014). Three replicates
per regime; cold sampled up to generation 33, hot up to generation 58.

1. **COVARE pipeline run.** Config
   `results/EmiricalAnalyses/config/tobler_2014_config.yaml`, output
   `results/EmiricalAnalyses/results_Tobler2014/`. Model
   `Generation * Treatment + (1 | Replicate)`; binomial SNP-wise models with the
   read-depth matrix; Gaussian PC-score models on PC1 and PC2 (two PC axes);
   windows of 50 kb (10 kb step), 100 kb (non-overlapping), 250 SNPs (125 step)
   and 5,000 SNPs (2,500 step). Bonferroni correction in the config.
2. **D_eff versus recombination.** Script
   `shell/EmpiricalAnalyses/recombination_correlation.sh` (wraps
   `R/run_recombination_correlation.R`), output
   `results/EmiricalAnalyses/recombination_correlation/`. Compares D_eff in
   100-kb non-overlapping windows with the Comeron et al. (2012) D. melanogaster
   map (release 6 coordinates, `data/RecombinationMap/Comeron_recomb_rates.xlsx`).
   Pearson and Spearman correlations. Only the Tobler dataset is used.
3. **D_eff around inversion breakpoints.** Script
   `results/EmiricalAnalyses/inversion_breakpoint_deff/run_deff_vs_inversion_distance.R`,
   output in the same folder. Six inversions scored by Kapun et al. (2014) in
   these populations. Breakpoint-proximal windows (within ±250 kb) are compared
   with control windows 250 kb–2 Mb away, both as raw differences and after
   ANCOVA adjustment for recombination rate. Benjamini–Hochberg correction across
   breakpoints within each window definition. **No wrapper in `shell/` runs this
   script**; it has to be started directly.

### 2.2 Simulations: neutral calibration

* **Design.** Forward simulations in SLiM (`shell/simulations/SimParSpace/SimulateSelection_Simple.slim`)
  of a 2-Mb chromosome under neutrality, with an ancestral population of 1,000
  diploids. The manuscript states a recombination rate of 2.5 × 10⁻⁸ per bp per
  generation, but the neutral run is started with `RECOMB_RATE=1e-8`, and the
  SLiM file defaults to `1e-8`. **The manuscript value and the run value differ
  and must be reconciled before submission.** Ten replicates per treatment,
  evolved 100 generations, sampled at generations 0, 25, 50, 75 and 100.
* **Datasets.** 100 independent neutral datasets sharing one founder population
  (`Run_Neutral_Simulations.sh`, `Generate_Neutral_Configs.R`, configuration
  generated with `SNP_SUBSET=3000` for the SNP-wise models).
* **Analysis.** Window PC-score LMMs on all SNPs, and SNP-wise binomial GLMMs on a
  subset of about 3,000 SNPs (20 datasets also with all SNPs,
  `Generate_FullSNP_Configs.R`). Window configurations: 20 kb (10 kb step), 50 kb
  (25 kb step), 250 SNPs (125 step), 5,000 SNPs (2,500 step). Random slopes
  for scaled generation within treatment-by-replicate.
  **Mismatch:** the manuscript states that inference uses PC1 only. The neutral
  config (`Generate_Neutral_Configs.R`) requests two PC axes
  (`n_pcs = 2`, cumulative-variance rule). The stored results must be checked
  to see which PCs were tested before the manuscript is finalised.
* **Multiple testing.** Family-wide Benjamini–Hochberg and Bonferroni correction
  within each dataset (`R/run_multiple_testing.R`, `p_adj_family`). Reported
  as family-wise error rate across datasets.
* **Re-run.** Window tests were re-run with the revised convergence and likelihood-ratio
  rules (`Run_Window_Rules_Rerun.sh`). The full workflow is
  `run_neutral_full_workflow.sh`; steps marked `# RUN:` are the heavy ones.
* **Outputs.** `results/simulations/SimParSpace/neutral/` (per-dataset COVARE
  results, `covare_results_rslope_newrules/`) and
  `results/simulations/SimParSpace/neutral_validation/` (manifest, summaries,
  figures, full-SNP calibration, `OUTPUT_FOLDERS.md`).

## 3. Running

```bash
# Print the three analyses in order (runs nothing)
bash datapaper/shell/main.sh
```

`main.sh` prints the commands for:

1. the Tobler COVARE pipeline run,
2. `recombination_correlation.sh` (after step 1),
3. `run_neutral_full_workflow.sh` (read the file first; most steps are commented as `# RUN:`).

The inversion analysis (2.1, step 3) is not in `main.sh`. Run it directly after
step 2.

## 4. Dependencies and known gaps

* R packages are checked by stage 00 of the core pipeline. `readxl` (needed by
  `recombination_correlation.sh`) is **not** in that list; install it manually.
  See the repository `README.md`, section 2.1.
* `qvalue` is optional. Without it, the pipeline falls back to BH with a warning.
* **Open items before submission:**
  * the neutral recombination-rate mismatch in 2.2 (2.5 × 10⁻⁸ in the manuscript,
    1 × 10⁻⁸ in the run);
  * the Tobler empirical tables use per-stratum BH, while the manuscript's
    significant counts (19,787 and 426,926) cannot be traced to the stored
    tables (951 and 419 significant rows);
  * the 3,000-SNP SNP-wise neutral run used the older convergence rules;
  * the full-SNP neutral runs cover 20 of the 100 datasets;
  * the Haller et al. (2026) citation has not been verified.

## 5. Path conventions

* Config paths are absolute and point into `datapaper/data/` (inputs) and
  `datapaper/results/` (outputs).
* The core pipeline is in the repository root (`shell/`, `R/`, `config/`).
* `data/`, `results/`, `doc/` and `shell/old/` are git-ignored. Only code, configs and
  this README are tracked, plus the Tobler config (see the root `.gitignore`).

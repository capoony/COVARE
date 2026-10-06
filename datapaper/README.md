# COVARE data paper — materials, analyses and guide

This folder contains everything behind the empirical and simulation
analyses of the data paper:

> **COVARE: a window-based framework for recovering latent evolutionary
> trajectories from allele-frequency covariance** (Kapun)

The core pipeline itself is NOT part of this folder: it lives one level up
in the repository (`shell/`, `R/`, `config/`, `scripts/`) and is documented
in the repository `README.md`.

## 1. Layout

```
datapaper/
├── data/                        # input datasets and reference files
│   ├── Tobler_2014/             #   thermal-selection Pool-seq AF/depth/metadata
│   │                            #   (THE empirical dataset of the data paper)
│   ├── InversionBreakpoints/    #   inversions_breakpoints_v5v6.txt (DrosEU, dm6)
│   ├── RecombinationMap/        #   Comeron et al. (2012) map (downloaded on
│   │                            #   first use by recombination_correlation.sh)
│   ├── Martins_2014/            #   other bundled datasets — NOT part of this
│   ├── Barghi_2017/             #   data paper; kept for completeness and run
│   └── pristionchus_2025/       #   by EmpiricalAnalyses/run_all_datasets.sh
├── results/                     # pipeline outputs and downstream analyses
│   ├── EmiricalAnalyses/
│   │   ├── config/              #   ready-to-run configs (tobler_2014_config.yaml,
│   │   │                        #   plus variants for the other bundled datasets)
│   │   ├── results_Tobler2014/  #   full stage 00-10 output of the Tobler run
│   │   ├── recombination_correlation/  # D_eff ~ recombination; parsed map
│   │   │                        #   (recombination_map_v6.tsv) for the inversions
│   │   ├── inversion_breakpoint_deff/  # D_eff around inversion breakpoints
│   │   └── results_Martins2014, pristionchus_2025, ...  # other datasets (not
│   │                            #   part of this data paper)
│   └── simulations/
│       ├── SimParSpace/         #   288-condition sweep outputs: configs+pbs/,
│       │                        #   analysis_simple/, analysis_matched/, ...
│       └── SimHapDeff/          #   configs/, COVARE_input/, COVARE_results/,
│                                #   deff_validation/
├── doc/                         # theory/manuscript drafts (legacy; the paper
│                                #   text governs interpretation)
└── shell/                       # runnable entry points for the analyses
    ├── main.sh                  #   guided entry point: DESCRIBES and RUNS
    │                            #   the empirical + simulation analyses
    ├── EmpiricalAnalyses/       #   Tobler pipeline runs, recombination
    │                            #   correlation, dataset runners
    └── simulations/             #   SimParSpace/ and SimHapDeff/ bundles
```

## 2. The analyses

### Empirical — Tobler et al. (2014) only

The data paper's empirical component uses the *D. melanogaster*
thermal-selection experiment of Tobler et al. (2014): three replicates each
of hot (18–28 °C) and cold (10–20 °C) regimes derived from the same
ancestral population, with Pool-seq sampling up to generation 33 (cold) /
58 (hot). Three steps:

1. **Pipeline run** → `results/EmiricalAnalyses/results_Tobler2014/`
   Core COVARE stages 00–10 driven by
   `results/EmiricalAnalyses/config/tobler_2014_config.yaml`
   (SNP-wise models + local PCA on physical and SNP-count windows;
   model `Generation*Treatment + (1|Replicate)`). Source of the
   genome-wide panels and PC trajectories (paper Fig. 2; Supp. Figs. 1–2).
2. **D_eff ~ recombination** → `results/EmiricalAnalyses/recombination_correlation/`
   Effective dimensionality per 100-kb NON-overlapping window against the
   Comeron et al. (2012) map (one window = one map bin; Pearson/Spearman).
   Also writes the parsed map (`recombination_map_v6.tsv`) needed by step 3
   (paper Fig. 3A).
3. **Inversion breakpoints** → `results/EmiricalAnalyses/inversion_breakpoint_deff/`
   D_eff within ±250 kb of the breakpoints of the six inversions scored by
   Kapun et al. (2014) in these populations vs. a 250 kb–2 Mb local control
   band; raw (Welch, 95 % CI) and recombination-adjusted (ANCOVA)
   contrasts, Benjamini–Hochberg corrected per window definition
   (paper Fig. 3B).

### Simulations

* **SimParSpace** — SLiM forward simulations of a 2-Mb region with a known
  selected locus (beneficial allele from standing variation) in a fully
  crossed design: 4 selection coefficients × 3 recombination rates × 3
  initial allele frequencies × 4 effective population sizes × 5/10
  replicates = **288 conditions with ground truth**. Each simulated dataset
  is analysed with the SNP-wise models and with COVARE (four window scales
  + multiscale combination) and localization of the causal region is
  scored → paper **Fig. 4**; the parameter-pooling audit → **Supp. Fig. 3**
  (scripts: `shell/simulations/SimParSpace/`;
  outputs: `results/simulations/SimParSpace/` incl. `analysis_simple/`).
* **SimHapDeff** — exact-haplotype validation of D_eff: K known founder
  haplotype trajectories are simulated, run through the COVARE pipeline as
  a PBS job array, and the recovered D_eff is checked against the known
  (effective) number of haplotype dimensions
  (`analyze_deff_validation.R` → `results/simulations/SimHapDeff/deff_validation/`;
  scripts: `shell/simulations/SimHapDeff/`).

## 3. Running

```bash
# describe everything (no side effects)
bash datapaper/shell/main.sh              # same as: --help / --list

# empirical component (Tobler pipeline run -> recombination -> inversions)
bash datapaper/shell/main.sh empirical
bash datapaper/shell/main.sh recomb       # single step
bash datapaper/shell/main.sh inversion    # needs 'recomb' first

# simulation components
bash datapaper/shell/main.sh simpar       # 288-condition sweep (heavy!)
bash datapaper/shell/main.sh simhap       # 3 stages; PBS array at stage 2

# everything
bash datapaper/shell/main.sh all
```

Common options: `--dry-run` (print commands without executing),
`--force`, `--install-deps` / `--no-install-deps`, `--from-stage N`
(simhap). The other bundled datasets can still be run with
`bash datapaper/shell/EmpiricalAnalyses/run_all_datasets.sh`; they are
**not** part of this data paper.

## 4. Path conventions

* Every script derives paths from its own location, so all commands above
  work from any working directory (they are shown from the repository root).
* Absolute paths inside `results/EmiricalAnalyses/config/*.yaml` point into
  `datapaper/data/` (inputs) and `datapaper/results/` (outputs).
* The core pipeline lives one level **above** `datapaper/` at the
  repository root (`shell/`, `R/`, `config/`, `scripts/`, documented in the
  repository `README.md`); the scripts here reach it via `REPO_ROOT`.
* `data/`, `results/` and `doc/` are git-ignored — only code, configs and
  documentation are tracked.

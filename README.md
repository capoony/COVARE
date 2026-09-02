# HaplotypePCA

```
evolutionary processes
  -> haplotype-frequency changes
  -> covariance among linked SNPs
  -> low-dimensional allele-frequency structure
  -> PCA-derived latent evolutionary trajectories
  -> statistical inference
```

PCA is treated as an **estimator of latent evolutionary trajectories**, not
as the evolutionary mechanism itself. The pipeline complements (does not
replace) conventional SNP-wise selection scans, and explicitly separates
unsupervised pattern discovery (PCA within genomic windows) from supervised
hypothesis testing (mixed-effects models fitted to PC scores).

---

## 1. Overview

The pipeline is orchestrated by `shell/main.sh`, which calls a sequence of
modular Bash wrapper scripts, each of which in turn calls a focused R script.
Bash is used for orchestration, dependency/logging/restart management; R is
used for all statistical analysis (`lme4`, `glmmTMB`), PCA/SVD, and plotting
(`ggplot2`); Python is not required.

### Pipeline stages

| # | Stage | Script | Notes |
|---|-------|--------|-------|
| 00 | Dependency check | `shell/00_check_dependencies.sh` | Verifies/installs R packages |
| 01 | Input validation | `shell/01_validate_input.sh` | Delimiter/compression detection, coordinate & sample matching, missingness |
| 02 | SNP filtering | `shell/02_filter_snps.sh` | Missingness, MAF, variance, weight, region filters |
| 03 | SNP-wise models | `shell/03_snpwise_models.sh` | GLM/GLMM per SNP (gaussian/binomial/quasibinomial/betabinomial) |
| 04 | Window definition | `shell/04_define_windows.sh` | Fixed physical (bp) and fixed SNP-count windows |
| 05 | PCA per window | `shell/05_pca_windows.sh` | Centered (unscaled) SVD, eigenvalues, D_eff, D_norm |
| 06 | PC-score models | `shell/06_pc_models.sh` | Gaussian mixed models fitted to selected PC scores |
| 07 | Multiple testing | `shell/07_multiple_testing.sh` | BH or Storey q-value, stratified per test family |
| 08 | Candidate regions | `shell/08_candidate_regions.sh` | Merges significant windows; SNP-wise vs. PCA overlap classification |
| 09 | Figures | `shell/09_figures.sh` | Manhattan plots, genomic tracks, scree plots, heatmaps, etc. |
| 10 | Report | `shell/10_report.sh` | Renders `R/run_report.Rmd` to HTML |


All stages are restartable: each writes a completion marker under
`<output_dir>/logs/.stage_complete_NN`, and `main.sh` skips already-completed
stages unless `--force` is given.

---

## 2. Requirements

* R (>= 4.0) with packages: `optparse`, `yaml`, `jsonlite`, `data.table`,
  `R.utils`, `lme4`, `glmmTMB`, `Matrix`, `MASS`, `ggplot2`, `patchwork`,
  `scales`, `viridisLite`, `future.apply`, `rmarkdown`, `knitr`.

  Optional: `qvalue` (Bioconductor) for Storey q-values — the pipeline
  automatically falls back to Benjamini-Hochberg with a warning if it is
  not installed.
* Bash >= 4 (associative arrays used in `main.sh`).
* Standard Unix tools: `gzip`, `awk`.

Dependencies are checked/installed automatically by stage 00:

```bash
bash shell/main.sh --config <config.yaml> --stage check_dependencies --install-deps
```

---

## 3. Quick start: run the end-to-end test

Generate the synthetic test dataset (3 chromosomes: a neutral region, a
region with one dominant coordinated haplotype trajectory, and a region with
two independent trajectories; 2 treatments x 4 replicates x 4 generations =
32 samples):

```bash
cd /media/inter/mkapun/projects/HaplotypePCA
bash shell/make_test_data.sh --outdir test/data --seed 42
```

Run the full pipeline on the test data:

```bash
bash shell/main.sh --config test/config/test_config.yaml --install-deps
```

Open the final report:

```bash
xdg-open test/results/09_reports/pipeline_summary_report.html
```

Typical runtime for the test dataset (3 chromosomes, ~900 SNPs, 87 windows,
32 samples): a few minutes on 4 threads.


---

## 4. Running a real analysis

An example configuration (`config/pipeline_config.yaml`) is preconfigured to
analyse the real Barghi et al. (2017) *Drosophila* Evolve-and-Resequence
dataset shipped in `data/Barghi_2017/`:

```bash
bash shell/main.sh --config config/pipeline_config.yaml --install-deps
```

To analyse your own dataset, copy the example config and edit the paths and
parameters:

```bash
cp config/pipeline_config.yaml config/my_analysis.yaml
# edit config/my_analysis.yaml
bash shell/main.sh --config config/my_analysis.yaml
```

### `main.sh` command-line options

```
--config <file>       Path to the pipeline configuration file (required)
--stage <name|NN>      Run only a single named or numbered stage, then exit
--from-stage <NN>       Resume execution starting at stage NN
--dry-run               Print the planned commands without executing them
--force                 Force re-execution of all stages, ignoring markers
--install-deps          Allow stage 00 to install missing R packages
--no-install-deps       Fail immediately if packages are missing
--threads <N>           Override compute.threads from the config
-h, --help              Show help
```

Examples:

```bash
# Dry run to preview the pipeline plan
bash shell/main.sh --config config/my_analysis.yaml --dry-run

# Re-run only the figures stage
bash shell/main.sh --config config/my_analysis.yaml --stage figures --force

# Resume after fixing a config issue partway through
bash shell/main.sh --config config/my_analysis.yaml --from-stage 05
```

---

## 5. Configuration file

See `config/pipeline_config.yaml` for the fully documented template. Key
sections:

* `paths` — input allele-frequency matrix, metadata, optional weight/depth
  matrix, output directory.
* `samples` — column names identifying sample/generation/treatment/replicate,
  and sample exclusions.
* `filtering` — SNP-level quality filters.
* `model` — fixed/random-effect formulas, focal term, family, and whether to
  use the weight matrix as a binomial denominator.
* `windows` — one or more physical (bp) and/or SNP-count window definitions.
* `pca` — scaling flag (default `false`, per the source document) and PC
  selection strategy.
* `multiple_testing` — BH or qvalue.

* `compute` — thread count and random seed.
* `plotting` — chromosome order and output formats.
* `runtime` — default dry-run / force-overwrite behaviour.

Relative paths in the config are resolved relative to the directory from
which `shell/main.sh` is invoked.

---

## 6. Input file formats

### 6.1 Allele-frequency matrix

TSV/CSV, optionally gzip-compressed (`.tsv`, `.txt`, `.csv`, and `.gz`
variants), with:

```
CHROM   POS   SNP_ID   Sample1   Sample2   Sample3 ...
```

`SNP_ID` is optional; `CHROM`/`POS` (or common synonyms such as
`Chromosome`/`Position`) are required. Allele frequencies must be in [0, 1].

### 6.2 Metadata table

One row per sample, at minimum:

```
Sample   Generation   Treatment   Replicate
```

(column names are configurable). The pipeline validates and reorders
metadata to match the allele-frequency matrix column order — it does not
rely on the original row order.

### 6.3 Optional weight/depth matrix

TSV/CSV, optionally gzip-compressed, with the same genomic coordinates as
the allele-frequency matrix (e.g. sequencing depth):

```
CHROM   POS   Sample1_weight   Sample2_weight   Sample3_weight ...
```

The weight matrix must consist of exactly a chromosome column, a position
column, and then **one weight column per sample, in the same order as the
sample columns of the allele-frequency matrix** (positional
correspondence). If the first line of the file is a header row (identified
by its first field starting with "Chrom", case-insensitive, e.g. `CHROM`,
`Chromosome`), that header row is skipped automatically; any per-sample
column names it contains are ignored — only column position matters. This
means weight/depth files with malformed or uninformative per-sample headers
(e.g. a header of just `CHROM POS SAMPLES` for many underlying per-sample
depth columns) are supported as-is, as long as the underlying data columns
are already in allele-frequency-matrix sample order. If the first line does
not look like a chromosome header, the file is read from its very first
line (no header assumed).

The weight/depth file does **not** need to contain exactly the same rows,
in the same order, as the allele-frequency matrix (it commonly comes from a
larger or differently filtered SNP call set). Instead, weight-matrix rows
are matched to the allele-frequency matrix by chromosome:position: rows
with no corresponding allele-frequency-matrix SNP are dropped, and the
retained rows are reordered to exactly match the allele-frequency matrix's
row order. Every SNP in the allele-frequency matrix must have a matching
chromosome:position entry in the weight matrix, or validation fails with a
clear error. Rows sharing the same chromosome:position (e.g. multi-allelic
sites split across multiple rows) are disambiguated by matching occurrence
order within each file (the 1st, 2nd, ... row seen at a given position in
the allele-frequency matrix is matched to the 1st, 2nd, ... row seen at
that same position in the weight matrix).

When supplied and `model.use_weights_as_denominator: true`,
binomial/beta-binomial SNP-wise models use the statistically valid count
formulation `cbind(successes, failures) ~ ...` instead of treating the
allele frequency as a continuous [0, 1] proportion.


---

## 7. Output structure

```
results/  (or test/results/ for the test run)
├── 00_validation/        validation_report.txt, missingness tables, removed samples
├── 01_filtered_data/      filtering_report.txt, removed_snps.tsv, filtered_data.rds
├── 02_snp_models/         snpwise_results.tsv (per-SNP GLM/GLMM results)
├── 03_windows/            windows.tsv (all enumerated windows + stats)
├── 04_pca/                windows_pca_summary.tsv, eigenvalues_long.tsv, pc_scores_long.tsv
├── 05_pc_models/          pc_model_results.tsv (Gaussian models on PC scores)
├── 06_multiple_testing/   *_adjusted.tsv (BH/qvalue-corrected p-values)
├── 07_candidate_regions/  candidate_regions.tsv (merged, classified regions)
├── 08_figures/            Manhattan plots, genomic tracks, scree plots, heatmaps, etc.
├── 09_reports/            pipeline_summary_report.html
└── logs/                  main_*.log, package_versions.csv, sessionInfo.txt, stage markers
```


Every stage produces both machine-readable long-format tables (`*.tsv`) and,
where applicable, compact summary tables suitable for manuscript figures.

---

## 8. Statistical conventions and documented assumptions

Following `doc/FullDokumentation.tex`, and flagged explicitly because the
document does not specify every implementation detail:

* **PCA centers but does not scale by default** (`pca.scale: false`).
  Scaling is available only as an explicit sensitivity analysis.
* **Effective dimensionality**: `D_eff = (sum(lambda))^2 / sum(lambda^2)`
  (participation ratio) computed over all non-zero eigenvalues;
  `D_norm = D_eff / rank`.
* **Binomial SNP-wise models**: when a weight/depth matrix is supplied, the
  proper count formulation `cbind(successes, failures)` is used; otherwise
  the pipeline falls back to treating the frequency as a continuous
  quasi-proportion response, with an explicit warning.
* **Model family dispatch**: gaussian random-effects models use
  `lmerTest::lmer` (see "Small-sample inference" below); binomial with
  random effects uses `lme4::glmer`; quasibinomial always uses
  fixed-effects-only `stats::glm` (no mixed-model equivalent exists in
  `lme4`); beta-binomial uses `glmmTMB::glmmTMB`.
* **Small-sample inference (Satterthwaite / LRT), and why**: Evolve-and-
  Resequence designs commonly have very few residual/random-effect degrees
  of freedom (e.g. n=6: 3 replicates x 2 generations). A plain
  `lme4::lmer()` Wald t-statistic is evaluated against a normal (z)
  reference distribution (i.e. implicitly infinite denominator df), which
  is severely anti-conservative at such small sample sizes and can produce
  artefactually "ridiculously small" (numerically underflowed) p-values
  that are a modeling artefact, not genuine evidence of extreme
  significance. To fix this consistently (without an inconsistent per-row
  fallback that would make results across SNPs/windows incomparable):
    - **Gaussian mixed models** (all PC-score models, and gaussian
      SNP-wise models) are fit via `lmerTest::lmer()` instead of
      `lme4::lmer()`. This computes a **Satterthwaite** denominator-degrees-
      -of-freedom approximation for every fixed-effect coefficient,
      applied uniformly to every fitted model. Satterthwaite (rather than
      Kenward-Roger) is used because it is fast enough to apply
      genome-wide (Kenward-Roger's O(p^3) small-sample bias correction is
      not computationally feasible at that scale), and is nearly
      indistinguishable from Kenward-Roger in accuracy for realistic
      mixed-model designs (Luke, *Behav Res* 2017). The resulting
      denominator df is reported per test in the `df_denom` output column.
    - **Binomial mixed models** (`lme4::glmer`) have no Satterthwaite/
      Kenward-Roger equivalent (these are normal-theory LMM results), so a
      likelihood-ratio test (dropping the focal term and comparing
      -2*log-likelihoods via a chi-squared test) is used instead, applied
      uniformly to every fitted model.
  - **Singular fits are NOT discarded.** A "singular fit" (a random-effect
    variance component estimated at its zero boundary; see
    `lme4::isSingular()`) is a real, statistically valid outcome of
    small-sample designs, not a numerical error, and is common with few
    groups/observations per random-effect level. It is flagged for
    transparency via the `is_singular` output column (and
    `failure_code = "singular_fit"`), but its
    Satterthwaite-adjusted/LRT-based estimate/std_error/statistic/p_value
    are still reported (never NA'd out), since the Satterthwaite/LRT
    approach reacts correctly to the boundary condition on its own.
    Discarding these rows would create differential missingness across
    SNPs/windows, biasing downstream comparisons. Only genuine
    **non-convergence** (`converged = FALSE`, i.e. the optimizer itself
    failed) still results in the estimate/std_error/statistic/p_value
    being set to `NA`, since such a fit is not interpretable at all.
* **PC sign is arbitrary**: hypothesis tests use the (sign-invariant) t/z
  statistic; the coefficient sign is retained for interpretation only and
  flagged accordingly in output tables.
* **Missing data**: complete-case filtering is the default at both the SNP

  level (global filtering stage) and the window level (any SNP row with a
  missing value within a window is dropped before PCA).

---

## 9. Explanation of key output files

| File | Description |
|------|-------------|
| `00_validation/validation_report.txt` | Full log of validation steps and warnings |
| `00_validation/missingness_per_snp.tsv` / `_per_sample.tsv` | Missing-data summaries |
| `01_filtered_data/filtering_report.txt` | Log of every filter applied and SNPs removed |
| `02_snp_models/snpwise_results.tsv` | One row per SNP: estimate, SE, statistic, p-value, convergence, failure code |
| `03_windows/windows.tsv` | One row per window: coordinates, SNP count, missingness, mean AF/weight |
| `04_pca/windows_pca_summary.tsv` | One row per window: rank, D_eff, D_norm, total variance, status |
| `04_pca/eigenvalues_long.tsv` | One row per window x PC: eigenvalue, variance proportion, cumulative variance |
| `04_pca/pc_scores_long.tsv` | One row per window x sample: PC scores |
| `05_pc_models/pc_model_results.tsv` | One row per window x PC: model results (see above) |
| `06_multiple_testing/*_adjusted.tsv` | Same tables with an added `p_adj` column |
| `07_candidate_regions/candidate_regions.tsv` | Merged significant regions with SNP-overlap and dimensionality classification |
| `08_figures/*` | All figures in the configured formats (PDF/PNG) |
| `09_reports/pipeline_summary_report.html` | Final consolidated HTML report |


---

## 10. Project structure

```
HaplotypePCA/
├── config/
│   └── pipeline_config.yaml       # documented example configuration
├── shell/                          # Bash orchestration
│   ├── main.sh                    # master orchestrator
│   ├── lib_common.sh              # logging, stage markers, config parsing
│   ├── 00_check_dependencies.sh ... 10_report.sh

│   └── make_test_data.sh
├── R/                              # R analysis scripts and libraries
│   ├── lib_config.R, lib_io.R, lib_windows.R, lib_pca.R, lib_models.R, lib_fdr.R
│   ├── run_validate_input.R ... run_figures.R
│   ├── render_report.R, run_report.Rmd
│   └── make_synthetic_dataset.R
├── test/
│   ├── config/test_config.yaml
│   └── data/                      # generated by make_test_data.sh
├── data/                           # real example datasets (Barghi_2017, etc.)
├── doc/FullDokumentation.tex       # theoretical framework (unmodified)
└── results/ (or test/results/)     # pipeline output (created at runtime)
```

---
# COVARE — COVariance of Allelic REsponses

A window-based framework for recovering latent evolutionary trajectories
from allele-frequency covariance.

COVARE partitions the genome into physical or SNP-count windows and runs
PCA independently within each window to summarize coordinated
allele-frequency variation among population-level samples (e.g. Pool-seq).
The resulting PC scores — regional allele-frequency trajectories — are
then tested against the experimental design (generation, treatment, their
interaction, replicate structure, contrasts) with (G)LMMs. A parallel
SNP-wise analysis on the same filtered variants provides the conventional
single-marker complement: SNP-wise tests keep maximal resolution when one
or a few variants dominate, while regional PCA can win when evidence is
distributed across several correlated SNPs. PCA itself is unsupervised and
is never interpreted as evidence for selection; inference happens only in
the statistical modelling step. PC scores are not haplotype-frequency
estimates and do not reconstruct haplotypes.

---

## 1. Overview

COVARE is orchestrated by `shell/main.sh`, which calls a sequence of
modular Bash wrappers, each invoking a focused R script. Bash handles
orchestration, dependency/logging/restart logic; R does all statistics
(`lme4`, `lmerTest`, `glmmTMB`), PCA/SVD and plotting (`ggplot2`).
Python is only needed for optional helpers outside the core stages
(`scripts/sync2AF.py` SYNC→AF/depth conversion).

Conceptually the workflow (Fig. 1 of the paper) is:

1. Validate inputs and filter SNPs (stages 00–02).
2. Branch into two complementary paths on the *same* filtered variants:
   SNP-wise (G)LMMs per SNP (stage 03) and regional PCA → (G)LMMs on
   PC scores (stages 04–06).
3. Multiple-testing correction per test family (stage 07), integration
   into candidate regions (stage 08), figures (stage 09) and an HTML
   report (stage 10).

### Pipeline stages

| # | Stage | Script | Output dir | Notes |
|---|-------|--------|------------|-------|
| 00 | Dependency check | `shell/00_check_dependencies.sh` | `logs/` | Verifies/installs R packages |
| 01 | Input validation | `shell/01_validate_input.sh` | `00_validation/` | Delimiter/compression detection, coordinate & sample matching, missingness |
| 02 | SNP filtering | `shell/02_filter_snps.sh` | `01_filtered_data/` | Missingness, MAF, variance, weight, region filters |
| 03 | SNP-wise models | `shell/03_snpwise_models.sh` | `02_snp_models/` | GLM/GLMM per SNP (gaussian/binomial/betabinomial; gaussian on arcsine square-root AF if no depth matrix) |
| 04 | Window definition | `shell/04_define_windows.sh` | `03_windows/` | Physical (bp) and SNP-count windows, overlapping via step size |
| 05 | PCA per window | `shell/05_pca_windows.sh` | `04_pca/` | Centered (unscaled) SVD per window, eigenvalues, D_eff |
| 06 | PC-score models | `shell/06_pc_models.sh` | `05_pc_models/` | Same experimental design fitted to PC scores (Gaussian mixed models) |
| 07 | Multiple testing | `shell/07_multiple_testing.sh` | `06_multiple_testing/` | BH / Storey q-value / Bonferroni, stratified per test family |
| 08 | Candidate regions | `shell/08_candidate_regions.sh` | `07_candidate_regions/` | Merges significant windows; SNP-wise vs. PCA overlap classification |
| 09 | Figures | `shell/09_figures.sh` | `08_figures/` | Manhattan plots, genome tracks, scree, trajectories — numbered sub-dirs |
| 10 | Report | `shell/10_report.sh` | `09_reports/` | Renders `R/run_report.Rmd` to HTML |

Stage 00 writes only to `logs/` (package manifest, `sessionInfo.txt`).
Every other stage `NN` writes to its output dir and a completion marker
`<output_dir>/logs/.stage_complete_NN`; `main.sh` skips completed stages
unless `--force` is given, and `--from-stage` / `--stage` allow
resume or single-stage runs.

---

## 2. Requirements

* R (>= 4.0) with packages (checked by stage 00, see
  `R/check_dependencies.R`): `optparse`, `yaml`, `jsonlite`, `data.table`,
  `R.utils`, `lme4`, `lmerTest`, `Matrix`, `MASS`, `car`, `ggplot2`,
  `patchwork`, `scales`, `viridisLite`, `future.apply`, `rmarkdown`, `knitr`,
  `glmmTMB` (required for `model.family: betabinomial`), `RhpcBLASctl`
  (optional — caps per-worker BLAS threads; an env-var fallback is applied
  automatically without it).

  Optional: `qvalue` (Bioconductor) for Storey q-values — the pipeline
  automatically falls back to Benjamini-Hochberg with a warning if it is
  not installed.
* Bash >= 4 (associative arrays used in `main.sh`).
* Standard Unix tools: `gzip`, `awk`.
* Python (>= 3) only for optional converters outside the core pipeline
  (`scripts/sync2AF.py` SYNC→AF/depth conversion).

Dependencies are checked by stage 00. Installation happens only when you pass
`--install-deps`:

```bash
bash shell/main.sh --config <config.yaml> --stage check_dependencies --install-deps
```

### 2.1 What happens when an R package is missing

* **Required packages** (all packages in `R/check_dependencies.R` except the
  optional ones): without `--install-deps`, stage 00 lists the missing
  packages, prints the `install.packages()` / `BiocManager::install()` command,
  and exits with status 1. The pipeline stops before any analysis. With
  `--install-deps`, stage 00 installs the missing CRAN packages (and
  `BiocManager` plus `qvalue` if needed). If an installation fails, stage 00
  exits with status 1 and the pipeline stops. `--no-install-deps` never
  attempts installation and fails at once.
* **`glmmTMB`**: needed only for `model.family: betabinomial`. If it is missing
  and that family is requested, the configuration check stops with an error
  that names the package. Other model families are unaffected.
* **`qvalue` (optional)**: if it is missing, the pipeline does not stop.
  `R/lib_fdr.R` falls back to Benjamini–Hochberg and prints a warning. The
  fallback is recorded only in that warning and in the console/log output,
  not as a column in the result tables. A run without `qvalue` therefore
  produces BH-adjusted values where the configuration asked for `qvalue`.
  Check the log for this warning when using `multiple_testing.method: qvalue`.
* **`RhpcBLASctl` (optional)**: if it is missing, thread capping falls back to
  environment variables. Results are not affected.
* **`readxl`**: used only by the recombination-rate correlation step
  (`R/run_recombination_correlation.R`). It is **not** in the stage 00 package
  list, so stage 00 does not report it as missing. That step stops at its
  first `library(readxl)` call if the package is absent. Install it with
  `install.packages("readxl")` before running that step.
* **Which R is used**: every stage calls `Rscript` from `PATH`. If `PATH`
  points to an R installation without the required packages, stage 00 reports
  them missing for that installation. Different `Rscript` binaries on `PATH`
  (for example a system R and a conda R) can therefore give different results.
  Check which one is used with `which -a Rscript`.

---

## 3. Quick start: run the end-to-end synthetic test

Generate the synthetic test dataset with `R/make_synthetic_dataset.R`
(3 chromosomes: `neutral` drift-only negative control, `rank1` one dominant
coordinated trajectory under Hot, `rank2` two independent trajectories;
2 treatments x 4 replicates x 4 generations = 32 samples with
Pool-seq-like binomial sampling noise; writes `allele_frequencies.tsv`,
`depth.tsv`, `metadata.csv`):

```bash
mkdir -p test/data
Rscript R/make_synthetic_dataset.R --outdir test/data --seed 42
```

Create a config for it (copy the template and point `paths.af_matrix`,
`paths.metadata`, `paths.weight_matrix`, `paths.output_dir` at the files
above), then run the full pipeline:

```bash
cp config/pipeline_config.yaml config/test_synthetic.yaml
# edit config/test_synthetic.yaml paths to test/data/...
bash shell/main.sh --config config/test_synthetic.yaml --install-deps
```

Open the final report:

```bash
xdg-open <your_output_dir>/09_reports/pipeline_summary_report.html
```

Typical runtime for the synthetic dataset (3 chromosomes, ~900 SNPs, 32
samples): a few minutes on a few threads.


---

## 4. Running a real analysis

`config/pipeline_config.yaml` is a fully documented **template with
placeholder paths** (`/path/to/your/...`) — edit it for your dataset.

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
* `pca` — centering/scaling and optional allele-frequency transform, plus
   the PC selection strategy. By default PCA centers without scaling on raw
   allele frequencies and the pipeline reports the first two PC axes (see
   section 8).
* `multiple_testing` — BH, qvalue, or bonferroni (other base-R `p.adjust`
  families such as `holm`, `hochberg`, `hommel`, `BY`, `fdr` are also accepted;
  see `R/lib_fdr.R`).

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
allele frequency as a continuous [0, 1] proportion. If no weight/depth
matrix is supplied, SNP-wise models are instead fit with a gaussian error
structure on arcsine square-root transformed allele frequencies
(`asin(sqrt(p))`), regardless of `model.family`.


---

## 7. Output structure

```
<output_dir>/  (whatever `paths.output_dir` points at)
├── 00_validation/        validation_report.txt, missingness tables, removed samples
├── 01_filtered_data/      filtering_report.txt, removed_snps.tsv, filtered_data.rds
├── 02_snp_models/         snpwise_results.tsv (per-SNP GLM/GLMM results)
├── 03_windows/            windows.tsv (all enumerated windows + stats)
├── 04_pca/                windows_pca_summary.tsv, eigenvalues_long.tsv, pc_scores_long.tsv
├── 05_pc_models/          pc_model_results.tsv (Gaussian models on PC scores)
├── 06_multiple_testing/   *_adjusted.tsv (BH/qvalue/bonferroni-corrected p-values)
├── 07_candidate_regions/  candidate_regions.tsv (merged, classified regions)
├── 08_figures/            figures, grouped into sub-directories (see section 7.1)
│   ├── 01_snpwise_manhattan/
│   ├── 02_snpwise_manhattan_contrasts/
│   ├── 03_pca_manhattan/<window_definition>/
│   ├── 04_pca_manhattan_contrasts/<window_definition>/
│   ├── 05_genome_tracks/<window_definition>/
│   ├── 06_compound_manhattan/
│   ├── 07_scree/
│   ├── 08_pc_trajectories/<window_definition>/
│   ├── 09_pc_trajectories_contrasts/<window_definition>/
│   ├── 10_snp_trajectories/<window_definition>/
│   ├── 11_snp_trajectories_contrasts/<window_definition>/
│   └── 12_candidate_regions/
├── 09_reports/            pipeline_summary_report.html
└── logs/                  main_*.log, package_versions.csv, sessionInfo.txt, stage markers
```


Every stage produces both machine-readable long-format tables (`*.tsv`) and,
where applicable, compact summary tables suitable for manuscript figures.

### 7.1 Figure sub-directories and the PC-axis limit

A full-dataset run produces one figure per **PC x window definition x focal
term (or contrast)** for several figure families, which easily amounts to
thousands of files. All figures therefore live in the numbered
sub-directories of `08_figures/` listed above rather than in `08_figures/`
itself; figure families that are crossed with window definition are nested
one level deeper into a per-window-definition sub-directory named after the
sanitized window definition (e.g.
`08_figures/03_pca_manhattan/physical_sz50000_st10000/`). File names are
unchanged and still contain the window definition, PC, focal term and/or
contrast, so a figure stays unambiguous when copied out of its directory.

In addition, every per-PC figure (PCA-window Manhattan, PC-score
trajectories, SNP-level allele-frequency trajectories, and their per-contrast
counterparts) is limited to the first `pca.pc_selection.n_pcs` PC axes, in
numeric order (PC1, PC2, ..., PC10, ...). With the default `n_pcs: 2` only
PC1 and PC2 figures are drawn; set `n_pcs: 0` to draw every PC present in
the results. This limit is applied by `R/run_figures.R` (**plotting only**):
model fitting and all machine-readable result tables continue to cover every
PC retained by `pca.pc_selection`. The scree plot is deliberately exempt,
since it visualizes the full eigenvalue spectrum used to choose the number
of PCs. The leading-PC variance track shows the first min(2, `n_pcs`) PCs of
each window definition.

---

## 8. Statistical conventions and documented assumptions

Following the COVARE methods (dimensionality reduction separated from
statistical inference), and flagged explicitly because the defaults matter
for interpretation:

* **PCA centers but does not scale by default** (`pca.scale: false`).
  Scaling is available only as an explicit sensitivity analysis.
* **PCA operates on raw allele frequencies by default** (`pca.transform:
  "none"`). An optional logit transform (`pca.transform: "logit"`) can be
  requested to variance-stabilize allele frequencies before centering/SVD;
  values are clipped to `[logit_epsilon, 1 - logit_epsilon]`
  (`pca.logit_epsilon`, default `0.001`) before applying `qlogis()`, since
  AF = 0 or 1 would otherwise map to +-Infinity. This is applied per window,
  after complete-case filtering and before centering, so it composes with
  `pca.scale` (e.g. logit + scale is a valid combination for sensitivity
  analyses). Off by default so existing configs/results are unaffected.
* **Effective dimensionality** `D_eff` is a *descriptive* measure of local
  covariance complexity, not an estimate of haplotype number, selected loci,
  or recombination rate. With normalized eigenvalue weights
  `w_i = lambda_i / sum(lambda)`, `D_eff = 1 / sum(w_i^2)` (participation
  ratio over all non-zero eigenvalues); `D_norm = D_eff / rank`. Low D_eff
  means covariance is concentrated in few dominant dimensions. Recombination
  is only one of several processes that shape local covariance.
* **Binomial SNP-wise models**: when a weight/depth matrix is supplied (and
  `model.use_weights_as_denominator: true`), the proper count formulation
  `cbind(successes, failures)` is used for `binomial`/`betabinomial`.
* **SNP-wise models without a weight/depth matrix**: if no weight/depth
  matrix is provided (or it is not used as the denominator), the configured
  `model.family` is overridden and every SNP is fit with a **gaussian error
  structure on arcsine square-root transformed allele frequencies**,
  `asin(sqrt(p))`. This variance-stabilizing transform accounts for the
  skewed variances of allele frequencies at low and high frequencies.
  Estimates/effect sizes in `snpwise_results.tsv` are therefore on the
  `asin(sqrt(p))` scale; the `model_family` column and `snpwise_summary.tsv`
  (`family`, `response_transform = asin_sqrt`) record what was actually fit.
  Random effects, if configured, are handled by `lmerTest::lmer`.
* **Model family dispatch**: gaussian random-effects models use
  `lmerTest::lmer` (see "Small-sample inference" below); binomial with
  random effects uses `lme4::glmer`; beta-binomial uses
  `glmmTMB::glmmTMB`.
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
* **Three kinds of p-values — never mix them.** Each is its own test family
  in stage 07:
  1. *Coefficient-level* (`snpwise_results.tsv`, `pc_model_results.tsv`;
     `focal_term`): a single-df test of ONE coefficient. For a factor with
     more than two levels, a bare term such as `Generation:Treatment` is
     resolved to the **first** matching coefficient (a contrast against the
     reference level), *not* to the whole term. The column `matched_coef_name`
     in the term table is the coefficient actually tested, and the column
     `p_value_method` records the reference distribution
     (`satterthwaite_t`, `wald_t`, `wald_z`, `lrt_chisq`, or
     `wald_z_lrt_failed` if a requested LRT could not be computed and the Wald
     z p-value was reported instead — also noted in `warning_msg`).
  2. *Omnibus* (`snpwise_omnibus.tsv`, `pc_omnibus.tsv`; stage 07 writes
     `*_omnibus_adjusted.tsv`): a joint multi-df test of the **whole** focal
     term, written only for terms spanning more than one coefficient
     (e.g. `Generation:Treatment` with ≥3 treatment levels). Test by model:
     Gaussian mixed model — Type III F-test with Satterthwaite denominator df
     (`lmerTest::anova`); `lm` — Type III F; `glm` — Type III likelihood-ratio
     χ²; `glmer` — likelihood-ratio χ² (term dropped, refit); `glmmTMB`
     (beta-binomial) — Type III Wald χ² (`car::Anova`). Columns: `test`,
     `statistic`, `df_num`, `df_denom`, `p_value`. For terms marginal to a
     higher-order interaction (e.g. `Generation` in `Generation * Treatment`)
     Type III tests depend on the factor coding; the omnibus test is
     unambiguous for the highest-order term.
  3. *Contrast-specific* (`*_slopes.tsv`, `*_contrasts.tsv`): treatment-specific
     slopes and arbitrary linear combinations of them, computed from the
     full coefficient covariance matrix. Reference distribution: Gaussian
     mixed models — t with the exact Satterthwaite df of that linear
     combination (`lmerTest::contest1D`); `lm` — t with residual df;
     `glm`/`glmer`/`glmmTMB` — asymptotic normal (Wald z).
* **Overdispersion.** For binomial fits the Pearson χ²/residual-df ratio is
  written to the `dispersion_ratio` column of `snpwise_results.tsv`
  (informational; no p-value is altered). Values well above 1 indicate
  extra-binomial variance, for which `model.family: betabinomial` is the
  appropriate family. With only a handful of biological replicates, all
  Wald/LRT p-values of GLMMs are asymptotic and should be interpreted
  cautiously.
* **Replicate identifiers.** `(1 | Replicate)` treats samples with the same
  replicate label as one random-effect level, across all treatment levels. If
  replicate labels are re-used between treatment arms but the populations are
  independent, use unique IDs or `(1 | Treatment:Replicate)`; stage 01 prints
  a WARNING when it detects shared labels with a bare `(1 | Replicate)`.
* **PC sign is arbitrary**: hypothesis tests use the (sign-invariant) t/z
  statistic; the coefficient sign is retained for interpretation only and
  flagged accordingly in output tables.
* **Missing data**: complete-case filtering is the default at both the SNP

  level (global filtering stage) and the window level (any SNP row with a
  missing value within a window is dropped before PCA).
* **Figures and multiple testing are consistent by construction.** Every
  Manhattan-style figure produced by stage 09 (`01_snpwise_manhattan`,
  `02_snpwise_manhattan_contrasts`, `03_pca_manhattan`,
  `04_pca_manhattan_contrasts`, `06_compound_manhattan`) plots the **raw**
  `p_value` on its natural `-log10(p)` scale (plotting `p_adj` directly
  would squash the vast majority of non-significant tests into a flat wall
  of points at y = 0), but multiple testing is still fully reflected: the
  dashed threshold line is drawn at the Bonferroni-adjusted alpha
  (`-log10(alpha_sig / family_n)`, computed from the genome-wide test
  family, per focal term, or per window definition x PC x contrast, over
  **all** chromosomes), and the highlighted SNPs/windows are exactly the
  rows with `p_adj < 0.05` in the stage 07 output
  (`06_multiple_testing/*_adjusted.tsv`, corrected with
  `multiple_testing.method`), i.e. exactly the windows that stage 08 merges
  and classifies into `07_candidate_regions/candidate_regions.tsv` and
  `candidate_regions_by_contrast.tsv`. Two consequences are worth keeping in
  mind when reading a figure:
  - Figures show only the chromosomes listed in `plotting.chroms` (by
    default the 5 major arms), whereas the correction families are
    genome-wide; each panel's subtitle therefore states how many of the
    family's tests are actually shown (e.g. "12 066 of 12 790 tests of this
    family shown"). A candidate region on an unplotted scaffold/Y is a
    genuine stage-08 region that the figure simply cannot display.
  - PCA-window figures are drawn per PC and capped at the first
    `pca.pc_selection.n_pcs` axes (see 7.1). Stage 08 builds candidate
    regions SEPARATELY per PC (grouped by the `pc` column, never
    pooling/min-ing `p_adj` across PCs), matching the per-PC Bonferroni
    families of stage 07, so a region reported "for PC1" is driven only by
    PC1's own `p_adj` and is exactly the set of windows highlighted in the
    PC1 figure (same for PC2, PC3, ...), subject only to the
    `pca.pc_selection.n_pcs` plotting cap.
  A figure is thus always a *subset*, never a *superset*, of the
  genome-wide significant set for the PCs it draws - figures must not be
  used as the primary source for candidate windows on unplotted
  chromosomes/PCs, but the significant sets they do show agree exactly with
  stage 08's per-PC candidate regions.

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
| `02_snp_models/snpwise_omnibus.tsv`, `05_pc_models/pc_omnibus.tsv` | Omnibus (multi-df) tests of whole focal terms; header-only if no focal term spans >1 coefficient |
| `06_multiple_testing/*_adjusted.tsv` | Same tables with an added `p_adj` column |
| `07_candidate_regions/candidate_regions.tsv` | Merged significant regions with SNP-overlap and dimensionality classification |
| `08_figures/<subdir>/*` | All figures in the configured formats (PDF/PNG), grouped into the numbered sub-directories listed in section 7.1 |
| `09_reports/pipeline_summary_report.html` | Final consolidated HTML report |


---

## 10. Project structure

```
COVARE_project/
├── config/
│   └── pipeline_config.yaml       # documented configuration template
├── shell/                          # Bash orchestration (core pipeline)
│   ├── main.sh                    # master orchestrator
│   ├── lib_common.sh              # logging, stage markers, config parsing
│   └── 00_check_dependencies.sh ... 10_report.sh
├── R/                              # R analysis scripts and libraries
│   ├── lib_config.R, lib_io.R, lib_windows.R, lib_pca.R, lib_models.R, lib_fdr.R
│   ├── run_validate_input.R ... run_figures.R
│   ├── render_report.R, run_report.Rmd
│   └── make_synthetic_dataset.R   # synthetic end-to-end test-data generator
└── scripts/                        # optional converters (sync2AF.py)
```

---
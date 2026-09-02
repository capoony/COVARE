# HaplotypePCA SLiM validation bundle

This bundle tests whether HaplotypePCA effective dimensionality (`D_eff`) tracks the known number/effective number of selected founder haplotype trajectories in forward SLiM simulations.

## Files

- `SimulateSelection_ExactHaplotypes.slim` — SLiM simulation with exactly K = 1, 2, 4, or 8 selected founder haplotypes.
- `run_compact_haplotype_validation.sh` — compact 200-run simulation design plus two neutral burn-ins.
- `build_haplotypepca_inputs.py` — converts per-sample SLiM AF outputs to HaplotypePCA-compatible `CHROM POS SNP_ID Sample...` matrices and metadata.
- `analyze_deff_validation.R` — joins HaplotypePCA `windows_pca_summary.tsv` output to simulation truth and produces calibration/spatial statistics and plots.
- `compact_haplotype_validation_design.tsv` — simulation design summary.

## 1. Run simulations

```bash
bash run_compact_haplotype_validation.sh /path/to/simulation_results /path/to/slim
```

After the simulations, HaplotypePCA inputs are written under:

```text
/path/to/simulation_results/HaplotypePCA_input/
```

Each condition has:

```text
K4_Ne1000_s0.05_r1e-8_af0.1_selected.AF.tsv
K4_Ne1000_s0.05_r1e-8_af0.1_selected.metadata.tsv
K4_Ne1000_s0.05_r1e-8_af0.1_selected.truth.tsv
```

The `.AF.tsv` and `.metadata.tsv` files are HaplotypePCA inputs. The `.truth.tsv` file is only for validation.

## 2. Run HaplotypePCA

Run each condition through HaplotypePCA with its AF and metadata file. Keep each analysis in a result directory whose name (or parent directory) contains the condition label, for example:

```text
haplotypepca_results/
  K1_Ne1000_s0.05_r1e-8_af0.1_selected/
    04_pca/windows_pca_summary.tsv
  K2_Ne1000_s0.05_r1e-8_af0.1_selected/
    04_pca/windows_pca_summary.tsv
  ...
```

## 3. Analyze D_eff calibration

```bash
Rscript analyze_deff_validation.R \
  --pca-root /path/to/haplotypepca_results \
  --truth-dir /path/to/simulation_results/HaplotypePCA_input \
  --outdir /path/to/deff_validation
```

The selected locus defaults to chromosome `2L`, position `1,000,000`.

Important outputs:

```text
condition_groundtruth.tsv
selected_windows.tsv
calibration_table.tsv
calibration_statistics.tsv
spatial_deff.tsv
figures/Deff_vs_Kinitial.pdf
figures/Deff_vs_realized_Keff.pdf
figures/Deff_relative_background_vs_K.pdf
figures/Deff_spatial_profiles.pdf
```

## Interpretation

The primary calibration is `D_eff` versus imposed `K_initial`, because HaplotypePCA `D_eff` is calculated per genomic window across the full sample matrix whereas `K_eff_true` is defined per simulated replicate/time point. Realized `K_eff` after generation 0 is therefore summarized at the condition level and used as a secondary validation target.

A convincing result should show a monotonic increase of selected-window `D_eff` with K, ideally strong Spearman/Pearson correlations across K = 1, 2, 4, 8, while robustness conditions reveal when recombination, weaker selection, or low starting frequency degrade calibration. Literal `D_eff = K` is stronger than necessary; systematic monotonic calibration is sufficient to support interpretation as an estimator of effective trajectory dimensionality.

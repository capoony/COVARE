#!/usr/bin/env Rscript
# ==============================================================================
# make_synthetic_dataset.R
#
# Generates a small synthetic test dataset for end-to-end testing of the
# COVARE pipeline, following the P = G %*% F haplotype-frequency
# framework of datapaper/doc/FullDokumentation.tex.
#
# The dataset contains 3 chromosomes:
#   - "neutral":  haplotype frequencies drift only; no treatment/generation
#                 effect. Serves as a negative control region.
#   - "rank1":    one haplotype contrast (2 haplotypes) responds coherently
#                 to Treatment x Generation in Treatment "Hot" only, producing
#                 a strong, approximately one-dimensional PC1 signal.
#   - "rank2":    two independent haplotype contrasts (3 haplotypes) respond
#                 to different treatments, producing signal split across
#                 PC1 and PC2 (a two-dimensional response).
#
# Design: 2 treatments (Hot, Cold) x 4 replicates x 4 generations (0,20,40,60)
#         = 32 samples. Pool-seq-like binomial sampling noise is added using
#         a per-SNP simulated depth (also written out as the weight matrix).
#
# Usage:
#   Rscript make_synthetic_dataset.R --outdir <dir> [--seed 42]
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

option_list <- list(
  make_option("--outdir", type = "character", default = "test/data", help = "Output directory"),
  make_option("--seed", type = "integer", default = 42, help = "Random seed")
)
opt <- parse_args(OptionParser(option_list = option_list))
set.seed(opt$seed)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# NOTE: Replicate identifiers are treatment-specific (not crossed), matching
# the standard experimental-evolution design of independent replicate
# populations nested within treatment (e.g. Hot replicates 1-4, Cold
# replicates 5-8). This is required for valid whole-block permutation of
# treatment labels among replicate populations (Stage 08).
treatments <- c("Hot", "Cold")
replicates_per_treatment <- 1:4
generations <- c(0, 20, 40, 60)

treat_rep <- rbindlist(list(
  data.table(Treatment = "Hot", Replicate = replicates_per_treatment),
  data.table(Treatment = "Cold", Replicate = replicates_per_treatment + length(replicates_per_treatment))
))
samples <- treat_rep[, CJ(Generation = generations), by = .(Treatment, Replicate)]
samples[, ID := sprintf("S_%s_R%d_G%d", Treatment, Replicate, Generation)]
setcolorder(samples, c("ID", "Generation", "Treatment", "Replicate"))
n_samples <- nrow(samples)
cat(sprintf("Generated metadata for %d samples.\n", n_samples))

fwrite(samples, file.path(opt$outdir, "metadata.csv"))

# ------------------------------------------------------------------------------
# Helper: simulate haplotype-frequency trajectories for one replicate
# population under a simple selection + drift model, for H haplotypes.
# response_strength: per-haplotype logit-scale generational slope (0 for
# neutral haplotypes). Trajectories are generated on the logit scale for
# haplotype-frequency contrasts and renormalized to sum to 1.
# ------------------------------------------------------------------------------
simulate_haplotype_traj <- function(gens, H, response_slopes, drift_sd = 0.15) {
  # response_slopes: length-H vector of per-generation logit shifts (relative)
  n_g <- length(gens)
  base_logit <- rnorm(H, 0, 0.3)  # ancestral haplotype composition (log-odds vs haplotype H)
  traj <- matrix(NA_real_, nrow = n_g, ncol = H)
  for (i in seq_len(n_g)) {
    g <- gens[i]
    drift <- rnorm(H, 0, drift_sd * sqrt(g / 60 + 0.01))
    logits <- base_logit + response_slopes * g + drift
    logits[H] <- 0  # reference haplotype
    ex <- exp(logits)
    traj[i, ] <- ex / sum(ex)
  }
  traj
}

build_region <- function(chrom, n_snp, bp_start, bp_step, H, G_matrix, response_slopes_by_treatment) {
  # G_matrix: m x H genotype matrix (0/1), same across all samples/replicates
  pos <- bp_start + (seq_len(n_snp) - 1) * bp_step

  P <- matrix(NA_real_, nrow = n_snp, ncol = n_samples)
  colnames(P) <- samples$ID

  unique_reps <- unique(samples[, .(Treatment, Replicate)])
  for (r in seq_len(nrow(unique_reps))) {
    treat <- unique_reps$Treatment[r]
    rep <- unique_reps$Replicate[r]
    sub_idx <- which(samples$Treatment == treat & samples$Replicate == rep)
    gens_here <- samples$Generation[sub_idx]
    ord <- order(gens_here)
    slopes <- response_slopes_by_treatment[[treat]]
    F_traj <- simulate_haplotype_traj(gens_here[ord], H, slopes)  # n_g x H
    # p_js = G %*% f_s  for each sample s (generation)
    P_sub <- G_matrix %*% t(F_traj)  # n_snp x n_g
    P[, sub_idx[ord]] <- P_sub
  }

  data.table(CHROM = chrom, POS = pos, SNP_ID = sprintf("%s_%d", chrom, pos), as.data.table(P))
}

# ------------------------------------------------------------------------------
# Region 1: "neutral" - drift only, no treatment effect. H=2 haplotypes,
# random genotype matrix, zero response slopes for both treatments.
# ------------------------------------------------------------------------------
n_snp_neutral <- 300
G_neutral <- matrix(sample(0:1, n_snp_neutral * 2, replace = TRUE), ncol = 2)
slopes_neutral <- list(Hot = c(0, 0), Cold = c(0, 0))
region_neutral <- build_region("neutral", n_snp_neutral, 1, 500, 2, G_neutral, slopes_neutral)

# ------------------------------------------------------------------------------
# Region 2: "rank1" - one dominant coordinated trajectory. H=2 haplotypes;
# haplotype 1 increases strongly under Hot only (logit slope > 0), producing
# a single-dimensional response concentrated in the middle of the region.
# ------------------------------------------------------------------------------
n_snp_rank1 <- 300
G_rank1 <- matrix(0L, nrow = n_snp_rank1, ncol = 2)
# central block of SNPs strongly tags haplotype 1 vs haplotype 2
central <- 100:200
G_rank1[central, 1] <- 1
G_rank1[-central, ] <- matrix(sample(0:1, (n_snp_rank1 - length(central)) * 2, replace = TRUE), ncol = 2)
slopes_rank1 <- list(Hot = c(0.06, 0), Cold = c(0, 0))
region_rank1 <- build_region("rank1", n_snp_rank1, 1, 500, 2, G_rank1, slopes_rank1)

# ------------------------------------------------------------------------------
# Region 3: "rank2" - two independent trajectories. H=3 haplotypes;
# haplotype 1 responds under Hot, haplotype 2 responds under Cold,
# haplotype 3 is the neutral reference. Two orthogonal-ish SNP blocks tag
# each contrast.
# ------------------------------------------------------------------------------
n_snp_rank2 <- 300
G_rank2 <- matrix(0L, nrow = n_snp_rank2, ncol = 3)
block_a <- 50:150   # tags haplotype 1 vs 3 (Hot response)
block_b <- 180:280  # tags haplotype 2 vs 3 (Cold response)
G_rank2[block_a, 1] <- 1
G_rank2[block_b, 2] <- 1
other <- setdiff(seq_len(n_snp_rank2), c(block_a, block_b))
G_rank2[other, ] <- matrix(sample(0:1, length(other) * 3, replace = TRUE), ncol = 3)
slopes_rank2 <- list(Hot = c(0.06, 0, 0), Cold = c(0, 0.06, 0))
region_rank2 <- build_region("rank2", n_snp_rank2, 1, 500, 3, G_rank2, slopes_rank2)

af_dt <- rbindlist(list(region_neutral, region_rank1, region_rank2))
cat(sprintf("Generated %d SNPs across 3 chromosomes.\n", nrow(af_dt)))

# ------------------------------------------------------------------------------
# Simulate Pool-seq sampling noise: draw a per-SNP-per-sample depth, then
# resample the true allele frequency as a binomial proportion.
# ------------------------------------------------------------------------------
sample_cols <- samples$ID
true_af <- as.matrix(af_dt[, sample_cols, with = FALSE])
# Clamp tiny floating-point overshoot (e.g. 1.0000000000000002) that would
# otherwise violate rbinom()'s prob <= 1 requirement.
true_af[true_af > 1] <- 1
true_af[true_af < 0] <- 0
depth <- matrix(rpois(length(true_af), lambda = 60) + 20, nrow = nrow(true_af))
obs_count <- matrix(rbinom(length(true_af), size = as.integer(depth), prob = true_af), nrow = nrow(true_af))
obs_af <- obs_count / depth

af_out <- copy(af_dt)
af_out[, (sample_cols) := as.data.table(obs_af)]

# Weight/depth matrix format contract (see README.md section 6.3): CHROM,
# POS, then one weight column per sample IN THE SAME ORDER as the
# allele-frequency matrix's sample columns (positional correspondence) - NO
# SNP_ID column, unlike the allele-frequency matrix.
depth_out <- copy(af_dt[, .(CHROM, POS)])
depth_out[, (sample_cols) := as.data.table(depth)]

fwrite(af_out, file.path(opt$outdir, "allele_frequencies.tsv"), sep = "\t")
fwrite(depth_out, file.path(opt$outdir, "depth.tsv"), sep = "\t")


cat("Synthetic dataset written to:", opt$outdir, "\n")
cat("Files: allele_frequencies.tsv, depth.tsv, metadata.csv\n")
quit(status = 0)

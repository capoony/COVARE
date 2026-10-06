# ==============================================================================
# lib_pca.R
#
# Core PCA / SVD routines implementing the mathematical framework of
# datapaper/doc/FullDokumentation.tex:
#
#   X = P %*% Cn                       (SNP-centering across samples)
#   X = U S V^T                        (reduced SVD, SNPs x samples)
#   lambda_k = sigma_k^2 / (m - 1)      (eigenvalue under sample covariance
#                                        normalization; m = number of SNPs)
#   pi_k = lambda_k / sum(lambda)       (variance proportion)
#   T = U S = S V^T ... (sample scores; here we follow the doc convention
#                         t_sk = sigma_k * v_sk, i.e. T = V %*% diag(sigma))
#   D_eff = (sum(lambda))^2 / sum(lambda^2)   (participation ratio /
#                                               effective dimensionality)
#   D_norm = D_eff / r                         (r = matrix rank)
#
# PCA is performed on SNP-centered (never scaled by default) allele
# frequencies, with samples as columns; centering is achieved by
# post-multiplying by the centering matrix C_n = I_n - (1/n) 11^T.
# ==============================================================================

#' Center each SNP (row) across samples (columns) and optionally scale to
#' unit variance (sensitivity analysis only; NOT the default).
#'
#' @param mat matrix, SNPs in rows, samples in columns
#' @param scale logical; if TRUE, additionally divide each row by its SD
#' @return centered (and optionally scaled) matrix
center_matrix <- function(mat, scale = FALSE) {
  row_means <- rowMeans(mat, na.rm = TRUE)
  x <- mat - row_means
  if (scale) {
    row_sd <- apply(mat, 1, sd, na.rm = TRUE)
    row_sd[row_sd == 0] <- NA_real_
    x <- x / row_sd
  }
  x
}

#' Logit-transform an allele-frequency matrix, optionally applied per window
#' BEFORE centering/SVD (pca.transform: "logit" in the config; default is
#' "none", i.e. PCA on raw allele frequencies, unchanged behaviour).
#'
#' Allele frequencies of exactly 0 or 1 map to +-Inf under the logit, so
#' values are first clipped to [epsilon, 1 - epsilon]. NA entries are passed
#' through unchanged (complete-case filtering happens upstream/downstream of
#' this call, not here).
#'
#' @param mat matrix, SNPs (rows) x samples (columns), values expected in
#'   [0, 1] (or NA)
#' @param epsilon clipping margin, must be in (0, 0.5); see pca.logit_epsilon
#' @return matrix of the same shape with logit(clip(mat, epsilon, 1-epsilon))
logit_transform_matrix <- function(mat, epsilon = 0.001) {
  if (is.na(epsilon) || epsilon <= 0 || epsilon >= 0.5) {
    stop("logit_transform_matrix: epsilon must be in (0, 0.5).", call. = FALSE)
  }
  clipped <- pmin(pmax(mat, epsilon), 1 - epsilon)
  dim(clipped) <- dim(mat)
  dimnames(clipped) <- dimnames(mat)
  qlogis(clipped)
}

#' Perform PCA on a window's allele-frequency sub-matrix via SVD, following
#' the eigenvalue/score conventions of the source document.
#'
#' @param mat matrix, SNPs (rows) x samples (columns); may contain NA (rows
#'   with NA should already have been removed upstream - complete-case default)
#' @param scale logical, sensitivity-analysis-only unit-variance scaling
#' @return list with eigenvalues, variance proportions, cumulative variance,
#'   sample scores (samples x k), SNP loadings (SNPs x k), rank, D_eff, D_norm
pca_window <- function(mat, scale = FALSE) {
  m <- nrow(mat)   # number of SNPs
  n <- ncol(mat)   # number of samples

  if (any(is.na(mat))) {
    stop("pca_window: input matrix contains missing values; complete-case filtering must occur upstream.", call. = FALSE)
  }
  if (m < 2 || n < 3) {
    stop("pca_window: window too small for PCA (need >=2 SNPs and >=3 samples).", call. = FALSE)
  }

  X <- center_matrix(mat, scale = scale)

  sv <- svd(X)
  sigma <- sv$d
  rank_r <- sum(sigma > 1e-8 * max(sigma))
  sigma <- sigma[seq_len(rank_r)]
  U <- sv$u[, seq_len(rank_r), drop = FALSE]
  V <- sv$v[, seq_len(rank_r), drop = FALSE]

  lambda <- sigma^2 / (m - 1)
  total_var <- sum(lambda)
  pi_k <- lambda / total_var
  cum_pi <- cumsum(pi_k)

  # Sample scores: t_sk = sigma_k * v_sk  ->  T = V %*% diag(sigma), n x r
  T_scores <- V %*% diag(sigma, nrow = rank_r, ncol = rank_r)
  # SNP loadings: u_jk (left singular vectors), m x r
  loadings <- U

  # Effective dimensionality (participation ratio) using ALL non-zero eigenvalues
  D_eff <- (sum(lambda))^2 / sum(lambda^2)
  D_norm <- D_eff / rank_r

  list(
    n_snps = m,
    n_samples = n,
    rank = rank_r,
    sigma = sigma,
    lambda = lambda,
    total_variance = total_var,
    variance_proportion = pi_k,
    cumulative_variance = cum_pi,
    sample_scores = T_scores,
    snp_loadings = loadings,
    D_eff = D_eff,
    D_norm = D_norm
  )
}

#' Select which PCs to retain for downstream modeling, according to the
#' configured strategy. Returns an integer vector of PC indices (1-based).
#'
#' @param pca_result output of pca_window()
#' @param strategy one of "fixed","individual_up_to","cumulative_variance",
#'   "eigenvalue_threshold","all_nonzero"
#' @param n_pcs used by "fixed" / "individual_up_to"
#' @param cum_var_threshold used by "cumulative_variance"
#' @param null_eigenvalue optional null-expectation threshold for
#'   "eigenvalue_threshold" strategy (e.g. from permutation/broken-stick);
#'   if NULL, defaults to the broken-stick expectation.
select_pcs <- function(pca_result, strategy, n_pcs = 2, cum_var_threshold = 0.8, null_eigenvalue = NULL) {
  r <- pca_result$rank
  if (r == 0) return(integer(0))

  if (strategy == "fixed") {
    return(seq_len(min(n_pcs, r)))
  }
  if (strategy == "individual_up_to") {
    return(seq_len(min(n_pcs, r)))
  }
  if (strategy == "cumulative_variance") {
    k <- which(pca_result$cumulative_variance >= cum_var_threshold)[1]
    if (is.na(k)) k <- r
    return(seq_len(k))
  }
  if (strategy == "eigenvalue_threshold") {
    if (is.null(null_eigenvalue)) {
      # Broken-stick null expectation over r dimensions
      bs <- sapply(seq_len(r), function(k) sum(1 / k:r) / r)
      keep <- which(pca_result$variance_proportion >= bs)
    } else {
      keep <- which(pca_result$lambda >= null_eigenvalue)
    }
    if (length(keep) == 0) return(integer(0))
    return(seq_len(max(keep)))
  }
  if (strategy == "all_nonzero") {
    return(seq_len(r))
  }
  stop("Unknown pc_selection.strategy: ", strategy, call. = FALSE)
}

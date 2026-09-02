# ==============================================================================
# lib_config.R
#
# Loads the pipeline YAML configuration, applies defaults for optional keys,
# resolves relative paths, and validates the presence of required fields.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(yaml)
}))

# ------------------------------------------------------------------------------
# Cap data.table's internal OpenMP thread pool to a small, fixed number.
#
# On very high-core-count machines (e.g. the 256-core server this pipeline is
# frequently run on), data.table's internal OpenMP-parallel operations - most
# notably merge()/`[.data.table` joins (bmerge()) - have been observed to
# segfault ("realloc(): invalid pointer", "*** stack smashing detected ***",
# or a bare SIGSEGV inside bmerge(), followed by R aborting with "Fehler:
# Keine weiteren Fehler-Behandler verfuegbar (rekursive Fehler?)" / "no more
# error handlers available (recursive errors?)"). This is a known class of
# data.table/OpenMP thread-oversubscription bug, and is made much worse in
# this pipeline because compute.threads (used for
# future.apply::plan(multisession, workers = ...)) is entirely independent of
# data.table's own internal thread pool: a stage that runs a large parallel
# future_lapply() step (e.g. run_pc_models.R, run_snpwise_models.R,
# run_pca_windows.R) and THEN performs a data.table merge() on the collected
# results (e.g. merging window annotations back onto per-window model
# results) can crash R entirely - even though the parallel modeling step
# itself already completed successfully - losing all in-memory results for
# that stage.
#
# Restricting data.table to a small, fixed number of threads (max 4) avoids
# the crash while keeping fread()/merge() reasonably fast. This is applied
# ONCE here, at lib_config.R source time (every pipeline stage sources this
# file via load_pipeline_config()), so all stages are protected without
# needing a per-script fix; see also the narrower, pre-existing version of
# this same workaround previously present only in run_figures.R.
# ------------------------------------------------------------------------------
if (requireNamespace("data.table", quietly = TRUE)) {
  suppressWarnings(data.table::setDTthreads(threads = min(4L, max(1L, data.table::getDTthreads(verbose = FALSE)))))
}

# ------------------------------------------------------------------------------
# Cap BLAS/LAPACK's internal thread pool to 1 thread per process.
#
# run_pc_models.R / run_snpwise_models.R / run_pca_windows.R all use
# future.apply::future_lapply() with plan(multisession, workers =
# compute$threads) to fit MANY models (lme4::lmer/glmer, stats::svd(), etc.)
# in parallel, one model per worker PROCESS. Each of those worker processes
# is a completely separate R session that, by default, still uses a
# multi-threaded BLAS/LAPACK library (e.g. OpenBLAS) for its own internal
# linear-algebra calls - and a multi-threaded BLAS defaults to spawning
# roughly as many internal threads as there are CPU cores on the machine.
#
# On a high-core-count machine (e.g. 256 cores), this means EVERY worker
# process independently tries to use ~256 BLAS threads for what are tiny
# per-SNP/per-window model fits, causing massive thread oversubscription
# (compute$threads workers x ~256 BLAS threads each). This has been observed
# to crash R with repeated low-level "*** caught segfault ***" /
# "address ... cause 'memory not mapped'" errors from deep inside the
# optimizer/BLAS call stack, DURING the parallel model-fitting step itself
# (i.e. before the later data.table merge() crash the pipeline log
# reports) - and, critically, any window/SNP whose worker segfaults this way
# has its result SILENTLY LOST (future_lapply cannot recover a result from a
# crashed worker), which is very likely the direct cause of unexplained gaps
# in the PCA-window Manhattan plots even after model refitting: many
# genomic windows quietly never produced ANY result row at all, rather than
# an NA'd-out "unreliable fit" row.
#
# Restricting BLAS/LAPACK to a single thread per worker process (each worker
# process still runs in parallel with the others, so the OUTER
# compute$threads-way parallelism is unaffected) eliminates this
# oversubscription. This is applied via both the standard OMP_NUM_THREADS /
# OPENBLAS_NUM_THREADS / MKL_NUM_THREADS environment variables (inherited by
# the future::multisession worker processes, which are freshly-spawned R
# sessions) and, if available, RhpcBLASctl::blas_set_num_threads() /
# omp_set_num_threads() for the current (parent) session itself.
# ------------------------------------------------------------------------------
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OMP_THREAD_LIMIT = "1", VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  tryCatch({
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
  }, error = function(e) NULL)
}



#' Load and validate the pipeline configuration file.
#' @param path path to the YAML config file
#' @param base_dir directory relative to which relative paths are resolved
#'   (default: directory containing the config file)
#' @return a nested list with defaults applied and paths resolved to absolute.
load_pipeline_config <- function(path, base_dir = NULL) {
  if (!file.exists(path)) {
    stop("Configuration file not found: ", path, call. = FALSE)
  }
  cfg <- yaml::read_yaml(path)

  if (is.null(base_dir)) {
    base_dir <- getwd()
  }

  resolve <- function(p) {
    if (is.null(p) || is.na(p) || p == "") return("")
    if (grepl("^/", p)) return(p)
    normalizePath(file.path(base_dir, p), mustWork = FALSE)
  }

  # --- paths ---
  if (is.null(cfg$paths)) stop("Config error: 'paths' section missing.", call. = FALSE)
  required_paths <- c("af_matrix", "metadata", "output_dir")
  for (rp in required_paths) {
    if (is.null(cfg$paths[[rp]]) || cfg$paths[[rp]] == "") {
      stop(sprintf("Config error: paths.%s is required.", rp), call. = FALSE)
    }
  }
  cfg$paths$af_matrix <- resolve(cfg$paths$af_matrix)
  cfg$paths$metadata <- resolve(cfg$paths$metadata)
  cfg$paths$weight_matrix <- resolve(cfg$paths$weight_matrix %||% "")
  cfg$paths$exclude_samples_file <- resolve(cfg$paths$exclude_samples_file %||% "")
  cfg$paths$output_dir <- resolve(cfg$paths$output_dir)

  # --- samples ---
  cfg$samples$id_col <- cfg$samples$id_col %||% "Sample"
  cfg$samples$generation_col <- cfg$samples$generation_col %||% "Generation"
  cfg$samples$treatment_col <- cfg$samples$treatment_col %||% "Treatment"
  cfg$samples$replicate_col <- cfg$samples$replicate_col %||% "Replicate"
  cfg$samples$exclude <- cfg$samples$exclude %||% list()

  # treatment_col may be given as a single string or as a YAML list of
  # strings, to support experiments with multiple crossed treatment factors
  # (e.g. bacterial and viral infection status), e.g.:
  #   treatment_col: "Treatment"
  # or
  #   treatment_col: ["bacterial", "viral"]
  # Normalize to a plain character vector; downstream stages validate that
  # every listed column exists and is non-missing, and combine them (via
  # interaction()) for plot color aesthetics. The model fixed_formula /
  # focal_term already support arbitrary column names/interactions
  # independently of this setting.
  cfg$samples$treatment_col <- as.character(unlist(cfg$samples$treatment_col))


  # --- input_format ---
  cfg$input_format$delimiter <- cfg$input_format$delimiter %||% "auto"

  # --- filtering ---
  cfg$filtering <- modifyList(list(
    max_missing_frac = 0.0,
    min_mean_af = 0.0,
    max_mean_af = 1.0,
    min_maf = 0.0,
    min_variance = 0.0,
    min_weight = 0,
    max_weight = 0,
    # Maximum allowed fraction of samples with an exact-zero allele frequency
    # at a SNP. SNPs with too many zero-frequency samples (e.g. sites that
    # are effectively absent/monomorphic in most pools, often driven by low
    # coverage or mapping artifacts) are removed, since they behave poorly
    # in binomial/beta-binomial models (near-boundary fits, non-convergence,
    # spurious extreme p-values). Default 0.10 (10%); set to 1.0 to disable.
    max_zero_frac = 0.10,
    remove_invariant = TRUE,
    remove_duplicated_positions = TRUE,
    exclude_chroms = list(),
    exclude_regions_bed = ""
  ), cfg$filtering %||% list())


  # --- model ---
  cfg$model <- modifyList(list(
    fixed_formula = "Generation * Treatment",
    random_formula = "",
    focal_term = "Generation:Treatment",
    family = "binomial",
    use_weights_as_denominator = TRUE
  ), cfg$model %||% list())

  # focal_term may be given as a single string or as a YAML list of strings,
  # e.g.:
  #   focal_term: "Generation:Treatment"
  # or
  #   focal_term: ["Generation", "Treatment", "Generation:Treatment"]
  # Normalize to a plain character vector so downstream stages can extract
  # and report results for every listed term from the SAME fitted model.
  cfg$model$focal_term <- as.character(unlist(cfg$model$focal_term))

  # --- windows ---
  if (is.null(cfg$windows)) stop("Config error: 'windows' section missing.", call. = FALSE)
  cfg$windows$physical <- cfg$windows$physical %||% list()
  cfg$windows$snp_count <- cfg$windows$snp_count %||% list()
  cfg$windows$min_snps_per_window <- cfg$windows$min_snps_per_window %||% 10
  if (length(cfg$windows$physical) == 0 && length(cfg$windows$snp_count) == 0) {
    stop("Config error: at least one window definition (physical or snp_count) is required.", call. = FALSE)
  }

  # --- pca ---
  cfg$pca <- modifyList(list(
    scale = FALSE,
    pc_selection = list(strategy = "cumulative_variance", n_pcs = 2, cum_var_threshold = 0.8)
  ), cfg$pca %||% list())

  # --- multiple_testing ---

  cfg$multiple_testing <- modifyList(list(method = "BH"), cfg$multiple_testing %||% list())

  # --- compute ---
  cfg$compute <- modifyList(list(threads = 1, seed = 42), cfg$compute %||% list())

  # --- plotting ---
  cfg$plotting <- modifyList(list(chrom_order_file = "", chroms = list(), formats = list("pdf", "png")), cfg$plotting %||% list())
  if (!is.null(cfg$plotting$chrom_order_file) && cfg$plotting$chrom_order_file != "") {
    cfg$plotting$chrom_order_file <- resolve(cfg$plotting$chrom_order_file)
  }

  # plotting$chroms: optional explicit whitelist + plot order of
  # chromosomes/contigs to include in ALL genomic figures (Manhattan plots
  # and genomic tracks), e.g.:
  #   chroms: ["X", "2L", "2R", "3L", "3R"]
  # When given (either directly as a YAML list, or indirectly via a
  # chrom_order_file with one chromosome name per line), ONLY the listed
  # chromosomes are plotted, in the listed order; any other
  # chromosomes/scaffolds/contigs present in the results (e.g. small
  # unplaced scaffolds) are silently dropped from the figures. This avoids
  # unreadable Manhattan plots when the reference assembly contains
  # hundreds/thousands of small scaffolds in addition to the main
  # chromosome arms. If left empty (the default), all observed
  # chromosomes are plotted (natural sort order), which is only
  # recommended for genomes with few contigs.
  cfg$plotting$chroms <- as.character(unlist(cfg$plotting$chroms %||% list()))


  # --- runtime ---
  cfg$runtime <- modifyList(list(dry_run = FALSE, force_overwrite = FALSE), cfg$runtime %||% list())

  cfg
}

`%||%` <- function(a, b) if (is.null(a)) b else a

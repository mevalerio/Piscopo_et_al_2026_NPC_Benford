#!/usr/bin/env Rscript

# =============================================================================
# UNIFIED BENFORD-SGED ANALYSIS PIPELINE
# =============================================================================
# Single file, reproducible execution with optional parallelism
# 
# Features:
#   - SGED data generation using fGarch::rsged()
#   - MAD (Mean Absolute Deviation) criterion
#   - Normality validation (Shapiro-Wilk, Anderson-Darling, KS)
#   - Benford's Law analysis (1st, 2nd, 12 digits)
#   - Parameter ranking by compliance
#   - Built-in test suite for validation
#   - Comprehensive output for debugging
#
# Usage:
#   Rscript benford_sged_unified.R n=10000 repetitions=500 test_mode=TRUE
#
# Parameters:
#   n              : Sample size per SGED config (default 10000)
#   repetitions    : Monte Carlo replicates per config (default 100)
#   p_values       : Shape parameters (default 1.0,1.5,2.0,2.5,3.0)
#   xis            : Skewness parameters (default 0.5,1.0,2.0)
#   n_perm         : Permutation resamples (default 500)
#   seed           : Random seed (default 20240926)
#   cores          : Parallel cores (default auto)
#   outdir         : Output directory (default outputs)
#   test_mode      : Run quick test first (default TRUE)
#   verbose        : Print progress messages (default TRUE)
#   rng_kind       : Per-repetition RNG: auto (default, original behaviour), lecuyer or mt (see README)
#
# =============================================================================

# =============================================================================
# SECTION 0: SETUP & CONFIGURATION
# =============================================================================

message("\n╔════════════════════════════════════════════════════════════════╗")
message("║  UNIFIED BENFORD-SGED ANALYSIS PIPELINE                       ║")
message("║  Single File, Reproducible + Parallel-Enabled                ║")
message("╚════════════════════════════════════════════════════════════════╝\n")

# Clear workspace: remove all objects from the current R session and free unused memory
rm(list = ls())  # delete every variable/function currently in memory
gc()             # garbage collection: release memory no longer needed

# Load required packages - MUST BE FIRST
# Install and load packages needed for the full pipeline
packages <- c("parallel", "fGarch", "MASS", "e1071", "nortest")  # list of required package names
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {          # check if the package is already installed
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)  # install it from CRAN if missing
  }
  library(pkg, character.only = TRUE)  # load the package into the current R session
}

# Parse command-line arguments: read any key=value pairs passed when running the script
cli_args <- commandArgs(trailingOnly = TRUE)  # capture arguments typed after the script name (e.g. n=10000)
cli_values <- list()                          # empty list that will store parsed key→value pairs
if (length(cli_args) > 0) {                  # only parse if at least one argument was provided
  for (token in cli_args) {                  # loop over each argument string
    if (grepl("=", token, fixed = TRUE)) {   # only process if the argument contains "=" (e.g. "n=10000")
      parts <- strsplit(token, "=", fixed = TRUE)[[1]]  # split "n=10000" into ["n", "10000"]
      key   <- parts[1]                      # left side of "=" is the parameter name
      value <- parts[2]                      # right side is the value as a string
      cli_values[[key]] <- value             # store in the named list for later lookup
    }
  }
}

# Configuration with defaults: if a setting was passed on the command line use it, otherwise fall back to the hard-coded default
config <- list(
  mu    = 0,      # SGED location parameter (mean = 0 means the distribution is centred at zero)
  sigma = 1,      # SGED scale parameter (sd = 1 means unit scale; controls spread of values)
  sample_size   = if ("n"           %in% names(cli_values)) as.integer(cli_values[["n"]])                                              else 10000,       # how many SGED random numbers to draw per repetition
  n_repetitions = if ("repetitions" %in% names(cli_values)) as.integer(cli_values[["repetitions"]])                                    else 100,         # how many independent Monte Carlo draws per parameter combination
  p_values      = if ("p_values"    %in% names(cli_values)) as.numeric(strsplit(cli_values[["p_values"]], ",", fixed = TRUE)[[1]])     else c(1.0, 1.5, 2.0, 2.5, 3.0),  # grid of SGED shape (tail) parameters nu to test
  xi_values     = if ("xis"         %in% names(cli_values)) as.numeric(strsplit(cli_values[["xis"]],      ",", fixed = TRUE)[[1]])     else c(0.5, 1.0, 2.0),             # grid of SGED skewness parameters xi to test (1=symmetric)
  n_perm        = if ("n_perm"      %in% names(cli_values)) as.integer(cli_values[["n_perm"]])                                         else 500,         # number of permutation resamples used to build the null distribution
  seed_value    = if ("seed"        %in% names(cli_values)) as.integer(cli_values[["seed"]])                                           else 20240926,    # fixed random seed so results are fully reproducible
  output_root   = if ("outdir"      %in% names(cli_values)) cli_values[["outdir"]]                                                     else "outputs",   # folder where all output files (CSV, LaTeX) are saved
  requested_cores = if ("cores"     %in% names(cli_values) && tolower(cli_values[["cores"]]) != "auto") as.integer(cli_values[["cores"]]) else max(1, detectCores() - 1),  # CPU cores to use; default = all available minus one
  test_mode     = if ("test_mode"   %in% names(cli_values)) tolower(cli_values[["test_mode"]]) == "true"                               else TRUE,        # if TRUE, run quick sanity checks before the main simulation
  verbose       = if ("verbose"     %in% names(cli_values)) tolower(cli_values[["verbose"]])   == "true"                               else TRUE,        # if TRUE, print timestamped progress messages to the console
  rng_kind      = if ("rng_kind"    %in% names(cli_values)) tolower(cli_values[["rng_kind"]])                                          else "auto"       # per-repetition RNG: "auto" (original behaviour), "lecuyer" or "mt"; see README
)
if (!config$rng_kind %in% c("auto", "lecuyer", "mt")) stop("rng_kind must be one of: auto, lecuyer, mt")

# Validate and finalize configuration: enforce sensible bounds and detect OS capabilities
config$n_perm       <- max(10L, config$n_perm)                         # need at least 10 permutations for a meaningful null distribution
config$mc_cores     <- max(1,   config$requested_cores)                # must always use at least 1 core
config$supports_fork <- .Platform$OS.type != "windows"                 # forking (cheap parallelism) only works on Linux/macOS, not Windows
config$use_psock    <- !config$supports_fork && config$mc_cores > 1    # on Windows with >1 core: use a PSOCK socket cluster instead

# Define log_msg: a helper that prints timestamped progress messages (only when verbose = TRUE)
log_msg <- function(msg, level = "INFO") {
  if (config$verbose) {                                  # skip printing entirely if verbose was set to FALSE
    timestamp <- format(Sys.time(), "%H:%M:%S")          # capture current time formatted as HH:MM:SS
    cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg))  # print: [time] [level] message
  }
}

log_msg("Loading required packages...")
required_packages <- c("ggplot2", "xtable", "nortest", "fGarch")  # packages needed for plots, LaTeX tables, normality tests, and SGED sampling
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {              # check whether the package is already installed
    log_msg(sprintf("Installing package '%s'...", pkg), "INSTALL")  # notify user before downloading
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)  # download and install from CRAN
  }
}

suppressPackageStartupMessages({   # load all four packages while suppressing noisy startup messages in the console
  library(ggplot2)   # for creating plots (heatmaps)
  library(xtable)    # for converting R data frames into LaTeX table code
  library(nortest)   # for Anderson-Darling and other normality tests
  library(fGarch)    # for sampling from the SGED distribution via rsged()
})

# Set RNG: configure the random number generator for reproducibility across parallel workers
RNGkind("L'Ecuyer-CMRG")          # L'Ecuyer-CMRG gives independent streams to each parallel worker
set.seed(config$seed_value)        # fix the master seed so every run with the same seed produces identical results
if (config$supports_fork) {
  parallel::mc.reset.stream()      # reset RNG streams so forked child processes start from the same base point
}

# Create output directories: make sure all folders that will receive output files exist before writing
output_dirs <- c(
  file.path(config$output_root, "raw"),      # folder for raw simulation CSV
  file.path(config$output_root, "tables"),   # folder for LaTeX (.tex) summary tables
  file.path(config$output_root, "figures")   # folder for LaTeX heatmap figures
)
for (dir_path in output_dirs) {
  if (!dir.exists(dir_path)) {               # only create if the directory does not already exist
    dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)  # create folder (and any missing parent folders)
  }
}

# Determine which parallel backend will be used (only for the log message below)
backend_label <- if (config$mc_cores <= 1L) {
  "sequential"        # only 1 core requested: run one repetition at a time
} else if (config$supports_fork) {
  "fork/mclapply"     # Linux/macOS: use fast process forking
} else {
  "psock/parLapply"   # Windows: use socket-based cluster
}
log_msg(sprintf("Configuration loaded successfully (cores=%d, backend=%s)", config$mc_cores, backend_label))

# =============================================================================
# SECTION 1: BENFORD'S LAW DEFINITIONS
# =============================================================================

log_msg("Initializing Benford's Law definitions...")

# Benford digit probabilities: theoretical frequencies predicted by Benford's Law
first_digits    <- 1:9     # possible values of the first significant digit (1 through 9)
second_digits   <- 0:9     # possible values of the second digit (0 through 9)
combined_digits <- 10:99   # possible two-digit prefixes (10 through 99)
ten_multiples   <- seq(10, 90, by = 10)  # needed for the second-digit formula: 10, 20, ..., 90

# First-digit Benford probability: P(D1=d) = log10(1 + 1/d)
first_digit_probs <- log10(1 + 1 / first_digits)

# Second-digit Benford probability: P(D2=d) = sum over k=1..9 of log10(1 + 1/(10k+d))
second_digit_probs <- sapply(second_digits, function(d) {
  sum(log10(1 + 1 / (ten_multiples + d)))  # sum contributions from all two-digit numbers with second digit d
})

# Joint first-two-digit Benford probability: P(D12=n) = log10(1 + 1/n) for n = 10..99
combined_digit_probs <- log10(1 + 1 / combined_digits)

# Helper function: convert numeric values into plain digit strings so we can extract leading digits
format_digit_strings <- function(values) {
  abs_values <- abs(values)                                                   # work with magnitudes — sign does not change the leading digits
  formatted  <- formatC(abs_values, format = "fg", digits = 15, flag = "#")  # render each number as a string with 15 significant digits (avoids scientific notation artefacts)
  formatted[!is.finite(abs_values)] <- NA_character_                          # replace Inf/NaN/NA with R's missing-value marker NA
  formatted  <- gsub("[^0-9]", "", formatted)                                 # strip decimal point, spaces, signs — keep only the raw digit characters
  formatted  <- sub("^0+", "", formatted, perl = TRUE)                        # strip any leading zeros so "00712" becomes "712"
  formatted[formatted == ""] <- NA_character_                                 # if the result is an empty string (value was exactly 0), mark as NA
  formatted                                                                    # return the cleaned digit strings
}

# Extract first, second, and joint (two-digit) leading digits from a numeric vector
extract_benford_digits <- function(values) {
  digit_strings <- format_digit_strings(values)         # first convert numbers to plain digit strings
  list(
    first  = as.integer(substr(digit_strings, 1, 1)),   # character 1 of the string = first significant digit
    second = as.integer(substr(digit_strings, 2, 2)),   # character 2 = second digit (NA if number has only one digit)
    joint  = as.integer(substr(digit_strings, 1, 2))    # characters 1-2 together = two-digit prefix (e.g. "314" → 31)
  )
}

# col_name: build a column name like "first_chi_sq" or "second_mad_pos" from its parts
# This avoids hard-coding column names scattered through the code
col_name <- function(type, metric, suffix = "") {
  base <- paste(type, metric, sep = "_")   # combine digit type and metric: e.g. "first" + "chi_sq" → "first_chi_sq"
  if (nzchar(suffix)) base <- paste0(base, suffix)  # append optional suffix like "_pos" or "_neg"
  base                                      # return the complete column name string
}

log_msg(sprintf("Benford definitions ready: %d first digits, %d second digits, %d joint combinations", 
                length(first_digits), length(second_digits), length(combined_digits)))

# =============================================================================
# SECTION 2: STATISTICAL TEST FUNCTIONS
# =============================================================================

log_msg("Defining statistical test functions...")

# evaluate_digit_block: run Chi-Square, permutation p-value, and MAD tests for one digit context
# digit_values : integer vector of observed digits (e.g. first digits of all sample values)
# type         : one of "first", "second", or "joint" — determines which Benford probabilities to use
evaluate_digit_block <- function(digit_values, type) {
  digit_values <- digit_values[!is.na(digit_values)]  # discard any NA entries (missing digits from short numbers)
  if (!length(digit_values)) {                         # if nothing is left, return all NAs — no test is possible
    return(list(chi_sq = NA_real_, p_asymp = NA_real_, p_perm = NA_real_, mad = NA_real_))
  }

  # Select Benford probabilities and count observed occurrences for the chosen digit type
  switch(type,
    first = {
      probs    <- first_digit_probs                          # theoretical Benford probs for digits 1-9
      nbins    <- length(first_digits)                       # number of bins = 9
      counts   <- tabulate(digit_values, nbins = nbins)      # count how many times each digit 1..9 appeared
      df_value <- nbins - 1                                  # chi-square degrees of freedom = bins - 1
    },
    second = {
      probs    <- second_digit_probs                           # theoretical Benford probs for digits 0-9
      nbins    <- length(second_digits)                        # number of bins = 10
      counts   <- tabulate(digit_values + 1L, nbins = nbins)   # +1 because tabulate is 1-indexed but second digits start at 0
      df_value <- nbins - 1                                    # chi-square degrees of freedom = 9
    },
    joint = {
      valid        <- digit_values >= min(combined_digits) & digit_values <= max(combined_digits)  # keep only two-digit values 10-99
      digit_values <- digit_values[valid]                                                           # discard out-of-range values
      if (!length(digit_values)) {
        return(list(chi_sq = NA_real_, p_asymp = NA_real_, p_perm = NA_real_, mad = NA_real_))      # nothing left after filtering
      }
      probs    <- combined_digit_probs                                                              # theoretical Benford probs for 10-99
      nbins    <- length(combined_digits)                                                           # number of bins = 90
      counts   <- tabulate(digit_values - min(combined_digits) + 1L, nbins = nbins)                # shift values to 1-indexed for tabulate
      df_value <- nbins - 1                                                                         # chi-square degrees of freedom = 89
    },
    stop("Unsupported digit type: ", type)  # safety guard: crash with a clear message if an invalid type is passed
  )

  total <- sum(counts)           # total number of valid observed digits
  if (total == 0) {              # if no valid digits at all, return NAs
    return(list(chi_sq = NA_real_, p_asymp = NA_real_, p_perm = NA_real_, mad = NA_real_))
  }

  # --- Chi-square goodness-of-fit test ---
  expected <- total * probs                              # expected count per bin under Benford's Law
  chi_sq   <- sum((counts - expected)^2 / expected)     # Pearson's chi-square statistic: sum of (obs-exp)^2/exp
  p_asymp  <- pchisq(chi_sq, df = df_value, lower.tail = FALSE)  # asymptotic p-value from the chi-square distribution

  # --- Permutation p-value: simulate chi-square statistics under the true Benford null ---
  null_counts <- rmultinom(config$n_perm, size = total, prob = probs)  # draw n_perm random digit tables of the same size, each following Benford
  diff_counts <- sweep(null_counts, 1, expected, FUN = "-")            # subtract expected counts from each simulated table
  perm_stats  <- colSums((diff_counts^2) / expected)                   # compute chi-square statistic for every permuted table
  p_perm      <- (sum(perm_stats >= chi_sq) + 1) / (config$n_perm + 1)  # fraction of permuted stats >= observed (with +1 continuity correction)

  # --- Mean Absolute Deviation (MAD): average absolute gap between observed and Benford frequencies ---
  observed <- counts / total            # convert raw counts to proportions (observed relative frequencies)
  mad      <- mean(abs(observed - probs))  # average pointwise absolute difference from Benford proportions

  list(chi_sq = chi_sq, p_asymp = p_asymp, p_perm = p_perm, mad = mad)  # return all four statistics as a named list
}

# evaluate_npc_fisher: NPC global test combining first/second/joint digits via Fisher's method
# magnitudes: numeric vector of positive values to test against Benford's Law
# Returns: list with p_npc (global NPC p-value)
# NPC preserves dependence by drawing joint 10-99 multinomial once per permutation,
# then marginalizing to first/second digits—unlike evaluate_digit_block which samples each digit type independently
evaluate_npc_fisher <- function(magnitudes) {
  magnitudes <- magnitudes[is.finite(magnitudes) & magnitudes > 0]
  if (!length(magnitudes)) {
    return(list(p_npc = NA_real_))
  }
  
  # Extract joint digits and filter to 10-99 range
  digit_info <- extract_benford_digits(magnitudes)
  d12_obs <- digit_info$joint[!is.na(digit_info$joint)]
  d12_obs <- d12_obs[d12_obs >= 10 & d12_obs <= 99]
  if (!length(d12_obs)) {
    return(list(p_npc = NA_real_))
  }
  
  # Observed joint counts (bins 10-99)
  counts12_obs <- tabulate(d12_obs - 9L, nbins = 90)
  total <- sum(counts12_obs)
  
  # Derive marginal counts from joint counts (dependence-preserving)
  d12_values_obs <- rep(10:99, times = counts12_obs)
  counts1_obs <- tabulate(d12_values_obs %/% 10, nbins = 9)           # first digit 1-9
  counts2_obs <- tabulate((d12_values_obs %% 10) + 1L, nbins = 10)    # second digit 0-9
  
  # Expected counts under Benford's Law
  expected1  <- total * first_digit_probs
  expected2  <- total * second_digit_probs
  expected12 <- total * combined_digit_probs
  
  # Observed chi-square statistics
  T1_obs  <- sum((counts1_obs - expected1)^2 / expected1)
  T2_obs  <- sum((counts2_obs - expected2)^2 / expected2)
  T12_obs <- sum((counts12_obs - expected12)^2 / expected12)
  
  # Permutation loop: draw joint 10-99 multinomial ONCE per permutation (key NPC step)
  null_counts12 <- rmultinom(config$n_perm, size = total, prob = combined_digit_probs)
  T1_perm  <- numeric(config$n_perm)
  T2_perm  <- numeric(config$n_perm)
  T12_perm <- numeric(config$n_perm)
  
  for (b in 1:config$n_perm) {
    C12 <- null_counts12[, b]
    # Derive marginals from the SAME joint draw
    d12_perm_values <- rep(10:99, times = C12)
    C1 <- tabulate(d12_perm_values %/% 10, nbins = 9)
    C2 <- tabulate((d12_perm_values %% 10) + 1L, nbins = 10)
    
    # Compute chi-squares for this permutation
    T1_perm[b]  <- sum((C1 - expected1)^2 / expected1)
    T2_perm[b]  <- sum((C2 - expected2)^2 / expected2)
    T12_perm[b] <- sum((C12 - expected12)^2 / expected12)
  }
  
  # Partial p-values
  p1  <- (sum(T1_perm >= T1_obs) + 1) / (config$n_perm + 1)
  p2  <- (sum(T2_perm >= T2_obs) + 1) / (config$n_perm + 1)
  p12 <- (sum(T12_perm >= T12_obs) + 1) / (config$n_perm + 1)
  
  # Fisher combined observed statistic
  T_NPC_obs <- -2 * (log(p1) + log(p2) + log(p12))
  
  # Build NPC null distribution
  T_NPC_perm <- numeric(config$n_perm)
  for (b in 1:config$n_perm) {
    p1_b  <- (sum(T1_perm >= T1_perm[b]) + 1) / (config$n_perm + 1)
    p2_b  <- (sum(T2_perm >= T2_perm[b]) + 1) / (config$n_perm + 1)
    p12_b <- (sum(T12_perm >= T12_perm[b]) + 1) / (config$n_perm + 1)
    T_NPC_perm[b] <- -2 * (log(p1_b) + log(p2_b) + log(p12_b))
  }
  
  # Global NPC p-value
  p_NPC <- (sum(T_NPC_perm >= T_NPC_obs) + 1) / (config$n_perm + 1)
  
  list(p_npc = p_NPC)
}

# compute_digit_statistics: run all Benford tests for a single simulated sample
# Returns one data-frame row containing every test statistic for every digit context
compute_digit_statistics <- function(simulated_values, xi_value, p_value, rep_id) {
  magnitudes <- abs(simulated_values)                          # Benford's Law applies to magnitudes (absolute values)
  valid_mask <- is.finite(magnitudes) & magnitudes > 0         # keep only finite positive values; zeros and Inf have no meaningful digits
  magnitudes <- magnitudes[valid_mask]                         # apply the filter

  # Pre-allocate a single-row data frame with NA for all statistics;
  # it will be filled in the loop below and returned at the end
  result_row <- data.frame(
    mu        = config$mu,    # record the SGED location parameter used
    sigma     = config$sigma, # record the SGED scale parameter used
    xi        = xi_value,     # record the skewness parameter for this run
    p         = p_value,      # record the shape (tail) parameter for this run
    repetition = rep_id,      # which Monte Carlo repetition this row belongs to
    # First digit
    first_chi_sq = NA_real_, first_p_asymp = NA_real_, first_p_perm = NA_real_, first_mad = NA_real_,
    first_chi_sq_pos = NA_real_, first_p_asymp_pos = NA_real_, first_p_perm_pos = NA_real_, first_mad_pos = NA_real_,
    first_chi_sq_neg = NA_real_, first_p_asymp_neg = NA_real_, first_p_perm_neg = NA_real_, first_mad_neg = NA_real_,
    # Second digit
    second_chi_sq = NA_real_, second_p_asymp = NA_real_, second_p_perm = NA_real_, second_mad = NA_real_,
    second_chi_sq_pos = NA_real_, second_p_asymp_pos = NA_real_, second_p_perm_pos = NA_real_, second_mad_pos = NA_real_,
    second_chi_sq_neg = NA_real_, second_p_asymp_neg = NA_real_, second_p_perm_neg = NA_real_, second_mad_neg = NA_real_,
    # Joint digit
    joint_chi_sq = NA_real_, joint_p_asymp = NA_real_, joint_p_perm = NA_real_, joint_mad = NA_real_,
    joint_chi_sq_pos = NA_real_, joint_p_asymp_pos = NA_real_, joint_p_perm_pos = NA_real_, joint_mad_pos = NA_real_,
    joint_chi_sq_neg = NA_real_, joint_p_asymp_neg = NA_real_, joint_p_perm_neg = NA_real_, joint_mad_neg = NA_real_,
    # NPC global test
    npc_p_perm = NA_real_,
    npc_p_perm_pos = NA_real_,
    npc_p_perm_neg = NA_real_
  )

  if (length(magnitudes) == 0) {
    return(result_row)
  }

  # Define contexts: overall, positive, negative
  context_definitions <- list(
    list(values = magnitudes, suffix = ""),
    list(values = simulated_values[simulated_values > 0], suffix = "_pos"),
    list(values = abs(simulated_values[simulated_values < 0]), suffix = "_neg")
  )

  digit_types <- c("first", "second", "joint")

  for (context in context_definitions) {
    suffix <- context$suffix
    context_vector <- context$values
    context_vector <- context_vector[is.finite(context_vector) & context_vector > 0]
    if (!length(context_vector)) next

    digit_info <- extract_benford_digits(context_vector)

    for (digit_type in digit_types) {
      stats <- switch(digit_type,
        first = evaluate_digit_block(digit_info$first, "first"),
        second = evaluate_digit_block(digit_info$second, "second"),
        joint = evaluate_digit_block(digit_info$joint, "joint")
      )

      result_row[[col_name(digit_type, "chi_sq", suffix)]] <- stats$chi_sq
      result_row[[col_name(digit_type, "p_asymp", suffix)]] <- stats$p_asymp
      result_row[[col_name(digit_type, "p_perm", suffix)]] <- stats$p_perm
      result_row[[col_name(digit_type, "mad", suffix)]] <- stats$mad
    }
  }

  # NPC global test per context (uses current RNG state from rep_seed)
  for (ctx_idx in seq_along(context_definitions)) {
    ctx <- context_definitions[[ctx_idx]]
    if (length(ctx$values) > 0) {
      npc_result <- evaluate_npc_fisher(ctx$values)
      result_row[[paste0("npc_p_perm", ctx$suffix)]] <- npc_result$p_npc
    }
  }

  result_row
}

log_msg("Statistical test functions ready")

# =============================================================================
# SECTION 3: QUICK VALIDATION TEST SUITE
# =============================================================================

if (config$test_mode) {
  log_msg("SECTION 3: Running quick validation tests...", "TEST")
  
  # TEST 1: fGarch sampler works
  log_msg("TEST 1: fGarch::rsged() sampler validation", "TEST")
  test_sample <- fGarch::rsged(1000, mean = 0, sd = 1, nu = 2.0, xi = 1.0)
  if (length(test_sample) == 1000 && is.numeric(test_sample)) {
    log_msg("  ✓ fGarch::rsged() produces correct output", "TEST")
  } else {
    log_msg("  ✗ ERROR: fGarch::rsged() failed", "ERROR")
    stop("fGarch sampler validation failed")
  }

  # TEST 2: Digit extraction works
  log_msg("TEST 2: Benford digit extraction", "TEST")
  test_digits <- extract_benford_digits(c(123.45, 678.90, 1.23))
  if (all(c(1, 6, 1) %in% test_digits$first)) {
    log_msg("  ✓ Digit extraction works correctly", "TEST")
  } else {
    log_msg("  ✗ ERROR: Digit extraction failed", "ERROR")
    stop("Digit extraction validation failed")
  }

  # TEST 3: Chi-square computation works
  log_msg("TEST 3: Statistical test computation", "TEST")
  test_results <- evaluate_digit_block(c(1, 2, 3, 4, 5, 6, 7, 8, 9), "first")
  if (!is.na(test_results$chi_sq) && !is.na(test_results$mad)) {
    log_msg(sprintf("  ✓ Chi-square = %.3f, MAD = %.4f", test_results$chi_sq, test_results$mad), "TEST")
  } else {
    log_msg("  ✗ ERROR: Statistical test computation failed", "ERROR")
    stop("Statistical test validation failed")
  }

  # TEST 4: Normality test on synthetic Normal data
  log_msg("TEST 4: Normality tests (Normal data should pass)", "TEST")
  normal_sample <- rnorm(5000, 0, 1)
  sw_result <- shapiro.test(normal_sample)
  log_msg(sprintf("  Shapiro-Wilk p-value: %.4f", sw_result$p.value), "TEST")
  if (sw_result$p.value > 0.05) {
    log_msg("  ✓ Normal data passes normality test", "TEST")
  } else {
    log_msg("  ⚠ Normal data fails normality test (random chance possible)", "TEST")
  }

  # TEST 5: NPC reproducibility
  log_msg("TEST 5: NPC reproducibility", "TEST")
  set.seed(99999)
  test_data1 <- abs(rnorm(1000, 50, 20))
  npc1 <- evaluate_npc_fisher(test_data1)
  
  set.seed(99999)
  test_data2 <- abs(rnorm(1000, 50, 20))
  npc2 <- evaluate_npc_fisher(test_data2)
  
  if (abs(npc1$p_npc - npc2$p_npc) < 1e-10) {
    log_msg(sprintf("  ✓ NPC is reproducible (p=%.4f both runs)", npc1$p_npc), "TEST")
  } else {
    log_msg(sprintf("  ✗ ERROR: NPC not reproducible (p1=%.4f, p2=%.4f)", npc1$p_npc, npc2$p_npc), "ERROR")
  }

  log_msg("All validation tests completed", "TEST")
  log_msg("")
}

# =============================================================================
# SECTION 4: MAIN SIMULATION LOOP
# =============================================================================

log_msg("SECTION 4: Starting main simulation loop...", "MAIN")

# Create parameter grid: build every combination of xi and p to be tested
parameter_grid <- expand.grid(
  xi = config$xi_values,   # all skewness values
  p  = config$p_values,    # all shape (tail) values
  KEEP.OUT.ATTRS = FALSE,  # don't carry over extra attributes from the input vectors
  stringsAsFactors = FALSE # keep numbers as numbers, not factors
)
parameter_grid <- parameter_grid[order(parameter_grid$xi, parameter_grid$p), ]  # sort rows for consistent ordering in output tables

log_msg(sprintf("Parameter grid: %d combinations (xi x p)", nrow(parameter_grid)))

# Pre-allocate a list with one slot per parameter combination to collect results
all_results_list <- vector("list", nrow(parameter_grid))

# simulate_single_repetition: draw one SGED sample and compute all its Benford statistics
# Each repetition gets its own deterministic seed derived from the master seed + a unique stream ID,
# so results are identical regardless of whether the code runs sequentially or in parallel.
simulate_single_repetition <- function(rep_idx, xi_value, p_value, grid_idx) {
  stream_id <- (grid_idx - 1L) * config$n_repetitions + rep_idx  # globally unique ID for this (grid position, repetition) pair
  rep_seed  <- as.integer(((as.numeric(config$seed_value) + as.numeric(stream_id) * 10007) %% 2147483646) + 1)  # deterministic seed derived from master seed and stream ID
  # RNG kind for this repetition. "auto" keeps the original behaviour: L'Ecuyer-CMRG when running
  # sequentially or with fork (Linux/macOS), but R's default Mersenne-Twister on Windows PSOCK workers,
  # which never receive the RNGkind() call made in the main process. "lecuyer"/"mt" force one kind
  # on every platform, so the archived results can be reproduced bit for bit on any operating system.
  if (config$rng_kind == "lecuyer") RNGkind("L'Ecuyer-CMRG")
  if (config$rng_kind == "mt")      RNGkind("Mersenne-Twister")
  set.seed(rep_seed)  # set the seed for this worker so this repetition is always reproducible

  sample_data <- fGarch::rsged(
    config$sample_size,   # how many random numbers to draw
    mean = config$mu,     # location parameter (0 = centred at zero)
    sd   = config$sigma,  # scale parameter (1 = unit scale)
    nu   = p_value,       # shape parameter: lower = heavier tails
    xi   = xi_value       # skewness parameter: 1 = symmetric, >1 = right-skewed, <1 = left-skewed
  )
  compute_digit_statistics(sample_data, xi_value, p_value, rep_idx)  # run all Benford tests and return a one-row data frame
}

# On Windows with multiple cores, set up a PSOCK socket cluster (fork is not available on Windows)
psock_cluster <- NULL  # default: no cluster (used only in the Windows multi-core path)
if (config$use_psock) {
  worker_count  <- min(config$mc_cores, config$n_repetitions)  # don't create more workers than there are repetitions
  log_msg(sprintf("Initializing PSOCK cluster with %d workers...", worker_count), "MAIN")
  psock_cluster <- parallel::makePSOCKcluster(worker_count)   # launch worker R processes connected via sockets
  on.exit({                                                    # register cleanup: always shut down the cluster when the script exits
    if (!is.null(psock_cluster)) {
      parallel::stopCluster(psock_cluster)  # kill worker processes and free resources
    }
  }, add = TRUE)

  parallel::clusterEvalQ(psock_cluster, {       # run this expression on every worker
    suppressPackageStartupMessages(library(fGarch))  # each worker needs fGarch to call rsged()
    NULL
  })

  parallel::clusterExport(
    psock_cluster,
    varlist = c(                                        # list of objects that each worker needs access to
      "config",                                        # all settings (sample size, seed, etc.)
      "compute_digit_statistics",                      # main function called inside each repetition
      "evaluate_digit_block",                          # helper called by compute_digit_statistics
      "evaluate_npc_fisher",                           # NPC global test function
      "extract_benford_digits",                        # helper called by compute_digit_statistics
      "format_digit_strings",                          # helper called by extract_benford_digits
      "col_name",                                      # utility for building column names
      "first_digits", "second_digits", "combined_digits", "ten_multiples",  # digit domain constants
      "first_digit_probs", "second_digit_probs", "combined_digit_probs",  # Benford theoretical probabilities
      "simulate_single_repetition"                     # the top-level function dispatched to each worker
    ),
    envir = environment()  # export from the current (global) environment
  )
}

# Main loop: iterate over every (xi, p) combination in the parameter grid
for (grid_idx in seq_len(nrow(parameter_grid))) {
  xi_value <- parameter_grid$xi[grid_idx]  # skewness parameter for this grid cell
  p_value  <- parameter_grid$p[grid_idx]   # shape parameter for this grid cell
  
  log_msg(sprintf("Processing [%d/%d]: xi = %.2f, p = %.2f", 
                  grid_idx, nrow(parameter_grid), xi_value, p_value), "MAIN")

  rep_indices <- seq_len(config$n_repetitions)  # vector 1, 2, ..., n_repetitions — one entry per Monte Carlo replicate

  if (config$mc_cores > 1L) {
    # Parallel execution path: distribute repetitions across CPU cores
    worker_count <- min(config$mc_cores, length(rep_indices))  # use at most as many workers as repetitions
    if (config$supports_fork) {
      # Linux/macOS: use mclapply which forks the process (fast, low overhead)
      rep_results <- parallel::mclapply(
        rep_indices,
        function(rep_idx) simulate_single_repetition(rep_idx, xi_value, p_value, grid_idx),
        mc.cores      = worker_count,  # number of forked worker processes
        mc.preschedule = TRUE,          # pre-assign chunks to workers for efficiency
        mc.set.seed   = FALSE           # seeds are set manually inside the function; don't override
      )
    } else {
      # Windows: use parLapply which sends tasks to pre-created PSOCK workers via sockets
      rep_results <- parallel::parLapply(
        psock_cluster,             # the cluster created above
        rep_indices,               # list of repetition indices to distribute
        simulate_single_repetition,  # function to call on each worker
        xi_value = xi_value,       # pass current xi to each worker
        p_value  = p_value,        # pass current p to each worker
        grid_idx = grid_idx        # pass grid index so workers can compute their deterministic seed
      )
    }
  } else {
    # Sequential execution path: run repetitions one at a time (single core)
    rep_results <- lapply(
      rep_indices,
      function(rep_idx) simulate_single_repetition(rep_idx, xi_value, p_value, grid_idx)
    )
  }

  # Stack the n_repetitions single-row data frames into one block for this (xi, p) combination
  all_results_list[[grid_idx]] <- do.call(rbind, rep_results)
  
  # Print a progress update every ~10% of the grid
  if (config$verbose && grid_idx %% max(1, nrow(parameter_grid) %/% 10) == 0) {
    log_msg(sprintf("  Progress: %.0f%% complete", 100 * grid_idx / nrow(parameter_grid)))
  }
}

# Merge all grid results into a single flat data frame (one row per repetition per parameter combination)
all_results_df <- do.call(rbind, all_results_list)
rownames(all_results_df) <- NULL  # reset row numbers to 1, 2, 3, ... (otherwise they would be nested e.g. "1.1", "1.2")

log_msg(sprintf("Simulation complete: %d total rows", nrow(all_results_df)), "MAIN")

# =============================================================================
# SECTION 5: SAVE RAW RESULTS
# =============================================================================

log_msg("SECTION 5: Saving raw results...", "OUTPUT")

raw_dir  <- file.path(config$output_root, "raw")                  # path to the raw/ sub-folder
raw_file <- file.path(raw_dir, "sged_benford_unified.csv")         # full path for the output CSV file
write.csv(all_results_df, file = raw_file, row.names = FALSE)      # write every row of results to CSV (no row-number column)
log_msg(sprintf("Saved: %s (%d rows, %d columns)", raw_file, nrow(all_results_df), ncol(all_results_df)))

# =============================================================================
# SECTION 6: AGGREGATION & RANKING
# =============================================================================

log_msg("SECTION 6: Aggregating results and ranking...", "ANALYSIS")

# Split the full results data frame into sub-groups, one per (xi, p) combination
# Each sub-group contains all n_repetitions rows for that parameter pair
summary_split <- split(all_results_df, 
                       list(all_results_df$xi, all_results_df$p),  # group by both xi and p jointly
                       drop = TRUE)                                   # drop empty combinations

# summarise_digit: collapse n_repetitions rows for one (xi,p) group into a single summary row
# digit_type: "first", "second", or "joint"
# suffix    : "" (overall), "_pos" (positive values), or "_neg" (negative values)
summarise_digit <- function(df, digit_type, suffix = "") {
  data.frame(
    xi            = df$xi[1],           # skewness parameter (same for all rows in this group)
    p             = df$p[1],            # shape parameter (same for all rows in this group)
    chi_sq_mean   = mean  (df[[col_name(digit_type, "chi_sq",  suffix)]], na.rm = TRUE),  # average chi-square across repetitions
    chi_sq_sd     = sd    (df[[col_name(digit_type, "chi_sq",  suffix)]], na.rm = TRUE),  # standard deviation of chi-square
    p_asymp_median = median(df[[col_name(digit_type, "p_asymp", suffix)]], na.rm = TRUE),  # median asymptotic p-value (robust to outliers)
    p_perm_median = median(df[[col_name(digit_type, "p_perm",  suffix)]], na.rm = TRUE),  # median permutation p-value (robust to outliers)
    mad_mean      = mean  (df[[col_name(digit_type, "mad",     suffix)]], na.rm = TRUE),  # average MAD across repetitions
    mad_sd        = sd    (df[[col_name(digit_type, "mad",     suffix)]], na.rm = TRUE)   # standard deviation of MAD
  )
}

# Build summary tables for the overall (sign-pooled) analysis, one table per digit type
digit_summaries <- list()
for (digit_type in c("first", "second", "joint")) {
  summary_rows            <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "")  # one row per (xi,p) group
  digit_summaries[[digit_type]] <- do.call(rbind, summary_rows)  # stack rows into a single data frame
}

# Create ranking table: rank all parameter combinations by combined chi-square + MAD compliance score
ranking_df <- data.frame()  # will accumulate rankings for all three digit types
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries[[digit_type]]
  
  # Normalize both metrics to [0,1] so they contribute equally to the combined score
  chi_sq_norm       <- df$chi_sq_mean / max(df$chi_sq_mean, na.rm = TRUE)  # 0 = best chi-sq compliance, 1 = worst
  mad_norm          <- df$mad_mean    / max(df$mad_mean,    na.rm = TRUE)   # 0 = best MAD compliance, 1 = worst
  df$combined_score <- 0.5 * chi_sq_norm + 0.5 * mad_norm                  # equal-weight average: lower = better Benford compliance
  df$rank           <- rank(df$combined_score)                              # rank 1 = best (lowest combined score)
  df$digit_type     <- digit_type                                           # tag which digit context this row belongs to
  
  ranking_df <- rbind(ranking_df, df)  # append to the multi-digit ranking table
}

log_msg(sprintf("Aggregation complete: %d parameter combinations ranked", nrow(ranking_df)))

# Sign-split aggregation: repeat the same summarisation separately for positive and negative subsamples
# digit_summaries_pos / _neg mirror the structure of digit_summaries but use _pos / _neg column suffixes
digit_summaries_pos <- list()  # will hold first/second/joint summaries for positive values only
digit_summaries_neg <- list()  # will hold first/second/joint summaries for negative values only
for (digit_type in c("first", "second", "joint")) {
  summary_rows_pos <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "_pos")  # aggregate _pos columns
  summary_rows_neg <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "_neg")  # aggregate _neg columns
  digit_summaries_pos[[digit_type]] <- do.call(rbind, summary_rows_pos)  # stack into one data frame
  digit_summaries_neg[[digit_type]] <- do.call(rbind, summary_rows_neg)  # stack into one data frame
}
log_msg("Sign-split (pos/neg) aggregation complete")

# NPC aggregation: collapse n_repetitions into summary statistics for NPC global test
summarise_npc <- function(df, suffix = "") {
  col <- paste0("npc_p_perm", suffix)
  data.frame(
    xi = df$xi[1],
    p = df$p[1],
    npc_p_median = median(df[[col]], na.rm = TRUE),
    npc_p_mean = mean(df[[col]], na.rm = TRUE),
    npc_reject_rate = mean(df[[col]] < 0.05, na.rm = TRUE)
  )
}

npc_summary     <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = ""))
npc_summary_pos <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = "_pos"))
npc_summary_neg <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = "_neg"))
log_msg("NPC aggregation complete")

# export_digit_summary_tex: write a top-10 summary table to a .tex file in the same format as the overall tables
# df          : summary data frame (one row per (xi, p) combination)
# digit_label : "first", "second", or "joint" — used in the caption and file label
# sign_label  : "positive" or "negative" — used in the caption
# file_path   : where to write the .tex file
export_digit_summary_tex <- function(df, digit_label, sign_label, file_path) {
  out    <- df[order(df$chi_sq_mean), ]  # sort by mean chi-square ascending (best compliance first)
  out    <- head(out, 10)                # keep only the top 10 parameter combinations
  tex_df <- data.frame(
    xi_val = formatC(out$xi,            format = "f", digits = 2),  # skewness parameter formatted to 2 decimal places
    nu_val = formatC(out$p,             format = "f", digits = 2),  # shape parameter formatted to 2 decimal places
    ChiSq  = formatC(out$chi_sq_mean,   format = "f", digits = 2),  # mean chi-square formatted to 2 decimals
    pPerm  = formatC(out$p_perm_median, format = "f", digits = 4),  # median permutation p-value formatted to 4 decimals
    MAD    = formatC(out$mad_mean,      format = "f", digits = 5)   # mean MAD formatted to 5 decimals
  )
  # Set proper LaTeX column names with Greek symbols
  colnames(tex_df) <- c("$\\xi$", "$\\nu$", "$\\chi^2$", "pPerm", "MAD")
  # Build the LaTeX table caption string
  cap <- sprintf(
    "Top 10 parameter combinations for %s digit --- %s values (ranked by Chi-Square). Permutation p-values for Pearson's $\\chi^2$ (pPerm) and MAD reported. Parameters: $\\xi$ (skewness), $\\nu$ (shape).",
    digit_label, sign_label
  )
  lbl <- sprintf("tab:%s_digit_summary_%s", digit_label, tolower(sign_label))  # LaTeX label e.g. "tab:first_digit_summary_positive"
  tbl <- xtable::xtable(tex_df, caption = cap, label = lbl, digits = NULL)     # convert data frame to an xtable object
  print(tbl,
        include.rownames  = FALSE,        # don't print R's automatic row numbers
        floating          = TRUE,         # wrap in a LaTeX table float environment
        table.placement   = "ht",         # LaTeX placement hint: here or top of page
        caption.placement = "top",        # put the caption above the table
        sanitize.text.function = function(x) {x},  # preserve LaTeX commands in column names
        file              = file_path)    # write directly to the .tex file (not to the console)
  log_msg(sprintf("Saved: %s", file_path))
}

# Export the 6 sign-split LaTeX tables: positive and negative, for each of the three digit types
tables_dir_signed <- file.path(config$output_root, "tables")  # destination folder
sign_cfg <- list(
  list(key = "pos", label = "positive", summaries = digit_summaries_pos),  # positive-subsample summaries
  list(key = "neg", label = "negative", summaries = digit_summaries_neg)   # negative-subsample summaries
)
for (sc in sign_cfg) {                                       # loop over pos and neg
  for (digit_type in c("first", "second", "joint")) {        # loop over all three digit contexts
    out_file <- file.path(
      tables_dir_signed,
      sprintf("%s_digit_summary_%s.tex", digit_type, sc$key)  # e.g. "first_digit_summary_pos.tex"
    )
    export_digit_summary_tex(
      df          = sc$summaries[[digit_type]],  # the pre-computed summary data frame
      digit_label = digit_type,                  # "first" / "second" / "joint"
      sign_label  = sc$label,                    # "positive" / "negative" (used in the caption)
      file_path   = out_file                     # where to save the .tex file
    )
  }
}
log_msg("Sign-split LaTeX tables exported (pos + neg, all digit types)")

# Export combined (overall) digit summary tables
log_msg("Exporting combined digit summary LaTeX tables...")
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries[[digit_type]]
  out <- df[order(df$chi_sq_mean), ]
  out <- head(out, 10)
  tex_df <- data.frame(
    xi_val = formatC(out$xi,            format = "f", digits = 2),
    nu_val = formatC(out$p,             format = "f", digits = 2),
    ChiSq  = formatC(out$chi_sq_mean,   format = "f", digits = 2),
    pPerm  = formatC(out$p_perm_median, format = "f", digits = 4),
    MAD    = formatC(out$mad_mean,      format = "f", digits = 5)
  )
  colnames(tex_df) <- c("$\\xi$", "$\\nu$", "$\\chi^2$", "pPerm", "MAD")
  
  cap <- sprintf(
    "Top 10 parameter combinations for %s digit (ranked by Chi-Square). Parameters: $\\xi$ (skewness), $\\nu$ (shape).",
    digit_type
  )
  lbl <- sprintf("tab:%s_digit_summary", digit_type)
  tbl <- xtable::xtable(tex_df, caption = cap, label = lbl, digits = NULL)
  
  out_file <- file.path(tables_dir_signed, sprintf("%s_digit_summary.tex", digit_type))
  print(tbl,
        include.rownames  = FALSE,
        floating          = TRUE,
        table.placement   = "ht",
        caption.placement = "top",
        sanitize.text.function = function(x) {x},
        file              = out_file)
  log_msg(sprintf("Saved: %s", out_file))
}
log_msg("Combined digit summary LaTeX tables exported")

# Export ranking comparison tables (Chi-Square vs MAD side-by-side)
log_msg("Creating ranking comparison tables (Chi-Square vs MAD)...")
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries[[digit_type]]
  
  # Rank by chi-square (lower = better)
  df_chi <- df[order(df$chi_sq_mean), ]
  df_chi <- head(df_chi, 5)
  
  # Rank by MAD (lower = better)
  df_mad <- df[order(df$mad_mean), ]
  df_mad <- head(df_mad, 5)
  
  # Create side-by-side LaTeX table
  out_file <- file.path(tables_dir_signed, sprintf("ranking_comparison_%s_digit.tex", digit_type))
  
  tex_lines <- c(
    "\\begin{table}[ht]",
    "\\centering",
    sprintf("\\caption{Top 5 parameter combinations for \\textbf{%s}: Chi-Square (left) versus MAD ranking (right). Lower values indicate better Benford compliance. Configurations ranked independently.}", digit_type),
    sprintf("\\label{tab:ranking_comparison_%s}", digit_type),
    "\\small",
    "\\begin{tabular}{cc|cc}",
    "\\multicolumn{2}{c|}{\\textbf{Chi-Square Ranking}} & \\multicolumn{2}{c}{\\textbf{MAD Ranking}} \\\\",
    "\\hline",
    "$(\\xi, \\nu)$ & $\\chi^2_{\\text{mean}}$ & $(\\xi, \\nu)$ & $\\text{MAD}_{\\text{mean}}$ \\\\",
    "\\hline"
  )
  
  # Add data rows
  for (i in 1:5) {
    chi_params <- sprintf("$(%.1f, %.1f)$", df_chi$xi[i], df_chi$p[i])
    chi_value <- sprintf("$%.2f$", df_chi$chi_sq_mean[i])
    mad_params <- sprintf("$(%.1f, %.1f)$", df_mad$xi[i], df_mad$p[i])
    mad_value <- sprintf("$%.5f$", df_mad$mad_mean[i])
    
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s & %s \\\\", chi_params, chi_value, mad_params, mad_value))
  }
  
  tex_lines <- c(tex_lines,
    "\\end{tabular}",
    "\\end{table}",
    ""
  )
  
  writeLines(tex_lines, out_file)
  log_msg(sprintf("Saved ranking comparison: %s", out_file))
}

# =============================================================================
# SECTION 7: BEST PARAMETER COMBINATIONS
# =============================================================================

log_msg("SECTION 7: Identifying best parameter combinations...", "ANALYSIS")

best_combos <- ranking_df[ranking_df$rank <= 5, ]                              # keep only the top-5 ranked combinations per digit type
best_combos <- best_combos[order(best_combos$digit_type, best_combos$rank), ]  # sort by digit type then rank for readable output

tables_dir <- file.path(config$output_root, "tables")         # path to the tables/ output folder
best_file  <- file.path(tables_dir, "best_parameter_combinations.csv")  # full path for the best-combos CSV
write.csv(best_combos, file = best_file, row.names = FALSE)   # write to CSV without row indices
log_msg(sprintf("Saved: %s (%d rows)", best_file, nrow(best_combos)))

# NPC-based ranking: rank parameter combinations by global NPC p-value
npc_ranking_df <- npc_summary
npc_ranking_df$rank <- rank(-npc_ranking_df$npc_p_median)  # higher p-value = better (rank 1 = highest)
npc_ranking_df <- npc_ranking_df[order(npc_ranking_df$rank), ]

# Save NPC ranking CSV (backward compatibility)
npc_file <- file.path(tables_dir, "best_parameter_combinations_npc.csv")
write.csv(head(npc_ranking_df, 10), file = npc_file, row.names = FALSE)
log_msg(sprintf("Saved NPC ranking: %s", npc_file))

# Save NPC ranking LaTeX (backward compatibility)
npc_tex_df <- data.frame(
  Rank = seq_len(min(10, nrow(npc_ranking_df))),
  xi_val = formatC(head(npc_ranking_df$xi, 10), format = "f", digits = 2),
  nu_val = formatC(head(npc_ranking_df$p, 10), format = "f", digits = 2),
  pNPC = formatC(head(npc_ranking_df$npc_p_median, 10), format = "f", digits = 4),
  RejectRate = formatC(head(npc_ranking_df$npc_reject_rate, 10), format = "f", digits = 3)
)
# Set proper LaTeX column names
colnames(npc_tex_df) <- c("Rank", "$\\xi$", "$\\nu$", "pNPC", "Reject Rate")
npc_tbl <- xtable::xtable(npc_tex_df, 
  caption = "Top 10 parameter combinations by NPC global p-value (median across repetitions). Higher p-value = better Benford compliance. NPC combines first/second/joint digit tests via Fisher's method with dependence-preserving permutations. Parameters: $\\xi$ (skewness), $\\nu$ (shape).", 
  label = "tab:npc_ranking",
  digits = NULL
)
print(npc_tbl, 
  file = file.path(tables_dir, "best_parameter_combinations_npc.tex"), 
  include.rownames = FALSE,
  floating = TRUE,
  table.placement = "ht",
  caption.placement = "top",
  sanitize.text.function = function(x) {x}
)
log_msg("NPC LaTeX table exported")

# =============================================================================
# NPC COMPARISON TABLE: Combined/Positive/Negative Sign-Split
# =============================================================================

log_msg("Creating NPC comparison table (combined/positive/negative)...", "ANALYSIS")

# Merge the three NPC summaries by (xi, p) to create wide-format comparison table
npc_comparison <- merge(npc_summary, npc_summary_pos, by = c("xi", "p"), suffixes = c("_combined", "_pos"))
npc_comparison <- merge(npc_comparison, npc_summary_neg, by = c("xi", "p"))
# Rename columns from the third merge for consistency
names(npc_comparison)[names(npc_comparison) == "npc_p_median"] <- "npc_p_median_neg"
names(npc_comparison)[names(npc_comparison) == "npc_p_mean"] <- "npc_p_mean_neg"
names(npc_comparison)[names(npc_comparison) == "npc_reject_rate"] <- "npc_reject_rate_neg"

# Rank by combined NPC p-value (higher is better)
npc_comparison$rank <- rank(-npc_comparison$npc_p_median_combined)
npc_comparison <- npc_comparison[order(npc_comparison$rank), ]

# Select top 10 and keep relevant columns
npc_comparison_top10 <- head(npc_comparison, 10)

# Save NPC comparison CSV
npc_comp_file <- file.path(tables_dir, "best_parameter_combinations_npc_comparison.csv")
write.csv(npc_comparison_top10, file = npc_comp_file, row.names = FALSE)
log_msg(sprintf("Saved NPC comparison: %s", npc_comp_file))

# Create LaTeX table with formatted columns
npc_comp_tex_df <- data.frame(
  Rank = npc_comparison_top10$rank,
  Xi = formatC(npc_comparison_top10$xi, format = "f", digits = 2),
  Nu = formatC(npc_comparison_top10$p, format = "f", digits = 2),
  pNPC_Comb = formatC(npc_comparison_top10$npc_p_median_combined, format = "f", digits = 4),
  pNPC_Pos = formatC(npc_comparison_top10$npc_p_median_pos, format = "f", digits = 4),
  pNPC_Neg = formatC(npc_comparison_top10$npc_p_median_neg, format = "f", digits = 4),
  Rej_Comb = formatC(npc_comparison_top10$npc_reject_rate_combined * 100, format = "f", digits = 1),
  Rej_Pos = formatC(npc_comparison_top10$npc_reject_rate_pos * 100, format = "f", digits = 1),
  Rej_Neg = formatC(npc_comparison_top10$npc_reject_rate_neg * 100, format = "f", digits = 1)
)

# Update column names for display
colnames(npc_comp_tex_df) <- c("Rank", "$\\xi$", "$\\nu$", 
                               "pNPC (Comb)", "pNPC (Pos)", "pNPC (Neg)",
                               "Rej\\% (Comb)", "Rej\\% (Pos)", "Rej\\% (Neg)")

npc_comp_caption <- "Top 10 SGED parameter combinations ranked by global NPC p-value (combined context). NPC combines first-digit, second-digit, and joint first-two-digit Benford tests via Fisher's method with dependence-preserving permutations. Higher p-values indicate better compliance with Benford's Law. Columns show NPC p-values (median across repetitions) and rejection rates (proportion of repetitions with $p < 0.05$, shown as percentages) for combined (all values), positive-only, and negative-only subsamples. Parameters: $\\xi$ (skewness), $\\nu$ (shape)."

npc_comp_tbl <- xtable::xtable(npc_comp_tex_df, 
  caption = npc_comp_caption,
  label = "tab:npc_comparison",
  digits = NULL
)

print(npc_comp_tbl,
  file = file.path(tables_dir, "best_parameter_combinations_npc_comparison.tex"),
  include.rownames = FALSE,
  floating = TRUE,
  table.placement = "ht",
  caption.placement = "top",
  sanitize.text.function = function(x) {x}  # preserve LaTeX commands in column names
)
log_msg("NPC comparison LaTeX table exported")

# =============================================================================
# CHI-SQUARE COMPARISON TABLE: Combined/Positive/Negative Sign-Split
# =============================================================================

log_msg("Creating chi-square comparison table (combined/positive/negative)...", "ANALYSIS")

# Average chi-square and MAD metrics across digit types for each (xi, p) combination
# Combined context
chi_sq_combined <- aggregate(cbind(chi_sq_mean, mad_mean) ~ xi + p, 
                             data = ranking_df, 
                             FUN = mean)

# Positive context: average across digit types
chi_sq_pos_list <- list()
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries_pos[[digit_type]]
  df$digit_type <- digit_type
  chi_sq_pos_list[[digit_type]] <- df
}
chi_sq_pos_all <- do.call(rbind, chi_sq_pos_list)
chi_sq_pos <- aggregate(cbind(chi_sq_mean, mad_mean) ~ xi + p,
                       data = chi_sq_pos_all,
                       FUN = mean)

# Negative context: average across digit types
chi_sq_neg_list <- list()
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries_neg[[digit_type]]
  df$digit_type <- digit_type
  chi_sq_neg_list[[digit_type]] <- df
}
chi_sq_neg_all <- do.call(rbind, chi_sq_neg_list)
chi_sq_neg <- aggregate(cbind(chi_sq_mean, mad_mean) ~ xi + p,
                       data = chi_sq_neg_all,
                       FUN = mean)

# Merge all three contexts
chi_sq_comparison <- merge(chi_sq_combined, chi_sq_pos, by = c("xi", "p"), suffixes = c("_combined", "_pos"))
chi_sq_comparison <- merge(chi_sq_comparison, chi_sq_neg, by = c("xi", "p"))
# Rename columns from third merge
names(chi_sq_comparison)[names(chi_sq_comparison) == "chi_sq_mean"] <- "chi_sq_mean_neg"
names(chi_sq_comparison)[names(chi_sq_comparison) == "mad_mean"] <- "mad_mean_neg"

# Rank by combined chi-square (lower is better)
chi_sq_comparison$rank <- rank(chi_sq_comparison$chi_sq_mean_combined)
chi_sq_comparison <- chi_sq_comparison[order(chi_sq_comparison$rank), ]

# Select top 10
chi_sq_comparison_top10 <- head(chi_sq_comparison, 10)

# Save chi-square comparison CSV
chi_sq_comp_file <- file.path(tables_dir, "best_parameter_combinations_chi_square_comparison.csv")
write.csv(chi_sq_comparison_top10, file = chi_sq_comp_file, row.names = FALSE)
log_msg(sprintf("Saved chi-square comparison: %s", chi_sq_comp_file))

# Create LaTeX table with formatted columns
chi_sq_comp_tex_df <- data.frame(
  Rank = chi_sq_comparison_top10$rank,
  Xi = formatC(chi_sq_comparison_top10$xi, format = "f", digits = 2),
  Nu = formatC(chi_sq_comparison_top10$p, format = "f", digits = 2),
  ChiSq_Comb = formatC(chi_sq_comparison_top10$chi_sq_mean_combined, format = "f", digits = 2),
  ChiSq_Pos = formatC(chi_sq_comparison_top10$chi_sq_mean_pos, format = "f", digits = 2),
  ChiSq_Neg = formatC(chi_sq_comparison_top10$chi_sq_mean_neg, format = "f", digits = 2),
  MAD_Comb = formatC(chi_sq_comparison_top10$mad_mean_combined, format = "f", digits = 5),
  MAD_Pos = formatC(chi_sq_comparison_top10$mad_mean_pos, format = "f", digits = 5),
  MAD_Neg = formatC(chi_sq_comparison_top10$mad_mean_neg, format = "f", digits = 5)
)

# Update column names for display
colnames(chi_sq_comp_tex_df) <- c("Rank", "$\\xi$", "$\\nu$",
                                  "$\\chi^2$ (Comb)", "$\\chi^2$ (Pos)", "$\\chi^2$ (Neg)",
                                  "MAD (Comb)", "MAD (Pos)", "MAD (Neg)")

chi_sq_comp_caption <- "Top 10 SGED parameter combinations ranked by chi-square statistic (combined context, averaged across first-digit, second-digit, and joint digit tests). Lower $\\chi^2$ and MAD values indicate better compliance with Benford's Law. Columns show mean $\\chi^2$ statistics and Mean Absolute Deviation (MAD) values across repetitions for combined (all values), positive-only, and negative-only subsamples. Parameters: $\\xi$ (skewness), $\\nu$ (shape)."

chi_sq_comp_tbl <- xtable::xtable(chi_sq_comp_tex_df,
  caption = chi_sq_comp_caption,
  label = "tab:chi_square_comparison",
  digits = NULL
)

print(chi_sq_comp_tbl,
  file = file.path(tables_dir, "best_parameter_combinations_chi_square_comparison.tex"),
  include.rownames = FALSE,
  floating = TRUE,
  table.placement = "ht",
  caption.placement = "top",
  sanitize.text.function = function(x) {x}  # preserve LaTeX commands in column names
)
log_msg("Chi-square comparison LaTeX table exported")

# Export combined heatmaps with NPC significance asterisks
export_combined_heatmap <- function(digit_df, npc_df, digit_type, title_text, filename, caption_text, label_text) {
  # digit_df: data frame with xi, p, mad_mean, chi_sq_mean, p_perm_median
  # npc_df:   data frame with xi, p, npc_p_median
  
  # Debug: check NPC data
  log_msg(sprintf("  NPC df has %d rows, columns: %s", nrow(npc_df), paste(names(npc_df), collapse=", ")))
  
  # Merge NPC data
  merged_df <- merge(digit_df, npc_df[, c("xi", "p", "npc_p_median")], by = c("xi", "p"), all.x = TRUE)
  
  # Debug: check NPC values
  npc_sig_count <- sum(merged_df$npc_p_median < 0.05, na.rm = TRUE)
  log_msg(sprintf("  Merged df: %d rows, %d with p<0.05", nrow(merged_df), npc_sig_count))
  if (nrow(merged_df) > 0) {
    sample_npc <- head(merged_df[!is.na(merged_df$npc_p_median), c("xi", "p", "npc_p_median")], 3)
    log_msg(sprintf("  Sample NPC values: %s", paste(capture.output(print(sample_npc, row.names=FALSE)), collapse=" ")))
  }
  
  # Get grid parameters from config
  xi_vals <- sort(unique(merged_df$xi))
  p_vals  <- sort(unique(merged_df$p))
  n_xi    <- length(xi_vals)
  n_p     <- length(p_vals)
  
  # Open file connection
  tikz_lines <- c()
  tikz_lines <- c(tikz_lines, "% Importable TikZ heatmap figure - generated by benford_sged_unified.R")
  tikz_lines <- c(tikz_lines, "\\begin{figure}[ht]")
  tikz_lines <- c(tikz_lines, "\\centering")
  tikz_lines <- c(tikz_lines, "\\hspace*{-1.5cm}")
  tikz_lines <- c(tikz_lines, "\\begin{tikzpicture}")
  tikz_lines <- c(tikz_lines, "\\begin{axis}[")
  tikz_lines <- c(tikz_lines, "  view={0}{90},")
  tikz_lines <- c(tikz_lines, "  colorbar,")
  tikz_lines <- c(tikz_lines, "  colormap={whitetored}{color=(white) color=(red)},")
  tikz_lines <- c(tikz_lines, "  colorbar style={ylabel={MAD}},")
  tikz_lines <- c(tikz_lines, sprintf("  point meta min=%.6f,", min(merged_df$mad_mean, na.rm = TRUE)))
  tikz_lines <- c(tikz_lines, sprintf("  point meta max=%.6f,", max(merged_df$mad_mean, na.rm = TRUE)))
  tikz_lines <- c(tikz_lines, "  shader=flat,")
  tikz_lines <- c(tikz_lines, sprintf("  title={\\textbf{%s}},", title_text))
  tikz_lines <- c(tikz_lines, "  xlabel={Shape Parameter ($\\nu$)},")
  tikz_lines <- c(tikz_lines, "  ylabel={Skewness ($\\xi$)},")
  
  # Dynamic sizing for A4 paper (21cm width, ~16cm usable with margins)
  # Calculate cell size to fit A4 width: 16cm / n_p columns
  cell_width_cm <- min(1.5, 16.0 / n_p)    # max 1.5cm per cell, scales down for many columns
  cell_height_cm <- min(1.3, 20.0 / n_xi)   # max 1.3cm per cell, scales down for many rows
  width_cm <- cell_width_cm * n_p           # total width = cells × cell_width
  height_cm <- cell_height_cm * n_xi        # total height = cells × cell_height
  tikz_lines <- c(tikz_lines, sprintf("  width=%.2fcm,", width_cm))
  tikz_lines <- c(tikz_lines, sprintf("  height=%.2fcm,", height_cm))
  
  # X-axis ticks (p values)
  xtick_str <- paste(seq_along(p_vals) - 1, collapse=", ")
  xticklabels_str <- paste(sprintf("%.1f", p_vals), collapse=", ")
  tikz_lines <- c(tikz_lines, sprintf("  xtick={%s},", xtick_str))
  tikz_lines <- c(tikz_lines, sprintf("  xticklabels={%s},", xticklabels_str))
  
  # Y-axis ticks (xi values)
  ytick_str <- paste(seq_along(xi_vals) - 1, collapse=", ")
  yticklabels_str <- paste(sprintf("%.2f", xi_vals), collapse=", ")
  tikz_lines <- c(tikz_lines, sprintf("  ytick={%s},", ytick_str))
  tikz_lines <- c(tikz_lines, sprintf("  yticklabels={%s},", yticklabels_str))
  
  # Adjust tick label font size for large grids
  tick_font <- if (n_p > 10 || n_xi > 6) "\\tiny" else "\\small"
  tikz_lines <- c(tikz_lines, sprintf("  xticklabel style={rotate=45, anchor=east, font=%s},", tick_font))
  tikz_lines <- c(tikz_lines, sprintf("  tick label style={font=%s},", tick_font))
  tikz_lines <- c(tikz_lines, "  enlarge x limits=false,")
  tikz_lines <- c(tikz_lines, "  enlarge y limits=false")
  tikz_lines <- c(tikz_lines, "]")
  
  # Add matrix plot data
  tikz_lines <- c(tikz_lines, "\\addplot[")
  tikz_lines <- c(tikz_lines, "  matrix plot*,")
  tikz_lines <- c(tikz_lines, sprintf("  mesh/cols=%d,", n_p))
  tikz_lines <- c(tikz_lines, sprintf("  mesh/rows=%d,", n_xi))
  tikz_lines <- c(tikz_lines, "  point meta=explicit")
  tikz_lines <- c(tikz_lines, "]")
  tikz_lines <- c(tikz_lines, "table[header=false, meta index=2] {")
  
  # Write matrix data: p_idx  xi_idx  mad_value
  for (xi_idx in seq_along(xi_vals)) {
    for (p_idx in seq_along(p_vals)) {
      row <- merged_df[merged_df$xi == xi_vals[xi_idx] & merged_df$p == p_vals[p_idx], ]
      if (nrow(row) > 0) {
        tikz_lines <- c(tikz_lines, sprintf("%d %d %.6f", p_idx - 1, xi_idx - 1, row$mad_mean[1]))
      }
    }
  }
  tikz_lines <- c(tikz_lines, "};")
  
  # Determine font sizes based on grid density
  # Smaller fonts for larger grids to prevent overlap
  total_cells <- n_xi * n_p
  if (total_cells <= 30) {
    chi_sq_fontsize <- 4.5    # larger font for small grids
    chi_sq_baselineskip <- 5.5
    asterisk_fontsize <- 3.5
    asterisk_baselineskip <- 4
    asterisk_offset <- 0.35  # vertical offset below chi-square
  } else if (total_cells <= 60) {
    chi_sq_fontsize <- 3.5
    chi_sq_baselineskip <- 4.5
    asterisk_fontsize <- 2.8
    asterisk_baselineskip <- 3.2
    asterisk_offset <- 0.32
  } else {
    chi_sq_fontsize <- 2.8      # smaller font for large grids (100+ cells)
    chi_sq_baselineskip <- 3.5
    asterisk_fontsize <- 2.2
    asterisk_baselineskip <- 2.6
    asterisk_offset <- 0.28
  }
  
  # Debug: log NPC data availability
  npc_count <- sum(!is.na(merged_df$npc_p_median))
  log_msg(sprintf("  Heatmap %s: %d cells, %d with NPC data", digit_type, total_cells, npc_count))
  
  # Add chi-square annotations and NPC asterisks
  asterisk_count <- 0
  for (xi_idx in seq_along(xi_vals)) {
    for (p_idx in seq_along(p_vals)) {
      row <- merged_df[merged_df$xi == xi_vals[xi_idx] & merged_df$p == p_vals[p_idx], ]
      if (nrow(row) > 0) {
        chi_sq_val <- row$chi_sq_mean[1]
        npc_p_val  <- row$npc_p_median[1]
        
        # Determine NPC significance asterisks
        npc_asterisk <- ""
        if (!is.na(npc_p_val) && is.finite(npc_p_val)) {
          if (npc_p_val < 0.001) {
            npc_asterisk <- "***"
          } else if (npc_p_val < 0.01) {
            npc_asterisk <- "**"
          } else if (npc_p_val < 0.05) {
            npc_asterisk <- "*"
          }
        }
        
        # Write chi-square value with dynamic font size
        tikz_lines <- c(tikz_lines, sprintf("\\node[font=\\fontsize{%.1f}{%.1f}\\selectfont] at (axis cs:%d,%d) {%.2f};", 
                                            chi_sq_fontsize, chi_sq_baselineskip,
                                            p_idx - 1, xi_idx - 1, chi_sq_val))
        
        # Write NPC asterisks below if present (ALWAYS show if significance exists)
        if (nzchar(npc_asterisk)) {
          tikz_lines <- c(tikz_lines, sprintf("\\node[font=\\fontsize{%.1f}{%.1f}\\selectfont] at (axis cs:%d,%.2f) {%s};",
                                              asterisk_fontsize, asterisk_baselineskip,
                                              p_idx - 1, xi_idx - 1 - asterisk_offset, npc_asterisk))
          asterisk_count <- asterisk_count + 1
        }
      }
    }
  }
  
  log_msg(sprintf("  Added %d NPC asterisk annotations to heatmap", asterisk_count))
  
  # Add grid cell borders - CONDITIONAL based on asymptotic p-value significance
  significant_count <- 0
  for (xi_idx in seq_along(xi_vals)) {
    for (p_idx in seq_along(p_vals)) {
      row <- merged_df[merged_df$xi == xi_vals[xi_idx] & merged_df$p == p_vals[p_idx], ]
      if (nrow(row) > 0) {
        p_asymp_val <- row$p_asymp_median[1]
        
        # Draw thick border only for cells with significant departure from Benford's Law
        if (!is.na(p_asymp_val) && is.finite(p_asymp_val) && p_asymp_val < 0.05) {
          x_left  <- p_idx - 1 - 0.5
          x_right <- p_idx - 1 + 0.5
          y_bottom <- xi_idx - 1 - 0.5
          y_top    <- xi_idx - 1 + 0.5
          tikz_lines <- c(tikz_lines, sprintf("\\draw[black, thick] (axis cs:%.1f,%.1f) rectangle (axis cs:%.1f,%.1f);",
                                              x_left, y_bottom, x_right, y_top))
          significant_count <- significant_count + 1
        }
      }
    }
  }
  
  log_msg(sprintf("  Drew borders for %d cells with significant departure (p_asymp < 0.05)", significant_count))
  
  tikz_lines <- c(tikz_lines, "\\end{axis}")
  tikz_lines <- c(tikz_lines, "\\end{tikzpicture}")
  tikz_lines <- c(tikz_lines, sprintf("\\caption{%s}", caption_text))
  tikz_lines <- c(tikz_lines, sprintf("\\label{%s}", label_text))
  tikz_lines <- c(tikz_lines, "\\end{figure}")
  tikz_lines <- c(tikz_lines, "")
  
  # Write to file
  writeLines(tikz_lines, filename)
  log_msg(sprintf("Exported combined heatmap: %s", filename))
}

# Export all combined heatmaps (overall context)
figures_dir <- file.path(config$output_root, "figures")
export_combined_heatmap(
  digit_df = digit_summaries[["first"]],
  npc_df = npc_summary,
  digit_type = "first",
  title_text = "First Digit Analysis",
  filename = file.path(figures_dir, "heatmap_combined_first_digit.tex"),
  caption_text = "\\textbf{First-Digit Combined Heatmap.} Color scale represents Mean Absolute Deviation (MAD) across the $(\\xi, \\nu)$ grid. Each cell shows the $\\chi^2$ statistic with NPC significance asterisks below: (*) $p < 0.05$, (**) $p < 0.01$, (***) $p < 0.001$.",
  label_text = "fig:first_digit_heatmap"
)

export_combined_heatmap(
  digit_df = digit_summaries[["second"]],
  npc_df = npc_summary,
  digit_type = "second",
  title_text = "Second Digit Analysis",
  filename = file.path(figures_dir, "heatmap_combined_second_digit.tex"),
  caption_text = "\\textbf{Second-Digit Combined Heatmap.} Color scale represents Mean Absolute Deviation (MAD) across the $(\\xi, \\nu)$ grid. Each cell shows the $\\chi^2$ statistic with NPC significance asterisks below: (*) $p < 0.05$, (**) $p < 0.01$, (***) $p < 0.001$.",
  label_text = "fig:second_digit_heatmap"
)

export_combined_heatmap(
  digit_df = digit_summaries[["joint"]],
  npc_df = npc_summary,
  digit_type = "joint",
  title_text = "Joint Digit Analysis",
  filename = file.path(figures_dir, "heatmap_combined_joint_digit.tex"),
  caption_text = "\\textbf{Joint First-Two-Digit Combined Heatmap.} Color scale represents Mean Absolute Deviation (MAD) across the $(\\xi, \\nu)$ grid. Each cell shows the $\\chi^2$ statistic with NPC significance asterisks below: (*) $p < 0.05$, (**) $p < 0.01$, (***) $p < 0.001$.",
  label_text = "fig:joint_digit_heatmap"
)

# Export sign-split combined heatmaps (positive and negative contexts)
for (sign_ctx in list(list(key = "positive", label = "Positive Only", df_list = digit_summaries_pos, npc_df = npc_summary_pos),
                      list(key = "negative", label = "Negative Only", df_list = digit_summaries_neg, npc_df = npc_summary_neg),
                      list(key = "combined", label = "All Values", df_list = digit_summaries, npc_df = npc_summary))) {
  for (digit_type in c("first", "second", "joint")) {
    digit_label_map <- c("first" = "First Digit", "second" = "Second Digit", "joint" = "Joint First-Two Digit")
    export_combined_heatmap(
      digit_df = sign_ctx$df_list[[digit_type]],
      npc_df = sign_ctx$npc_df,
      digit_type = digit_type,
      title_text = sprintf("%s - %s", digit_label_map[[digit_type]], sign_ctx$label),
      filename = file.path(figures_dir, sprintf("heatmap_combined_%s_digit_%s.tex", digit_type, sign_ctx$key)),
      caption_text = sprintf("\\textbf{%s Combined Heatmap - %s.} Color scale represents Mean Absolute Deviation (MAD) across the $(\\xi, \\nu)$ grid. Each cell shows the $\\chi^2$ statistic with NPC significance asterisks below: (*) $p < 0.05$, (**) $p < 0.01$, (***) $p < 0.001$.", 
                             digit_label_map[[digit_type]], sign_ctx$label),
      label_text = sprintf("fig:%s_digit_heatmap_%s", digit_type, sign_ctx$key)
    )
  }
}

log_msg("All combined heatmaps with NPC asterisks exported")

# =============================================================================
# SECTION 8: NORMALITY VALIDATION
# =============================================================================

log_msg("SECTION 8: Normality validation (p=2, xi=1.0 should pass)...", "VALIDATION")

normality_results <- list()

# Three test configurations: normal baseline, skewed normal, and heavy-tailed
test_configs <- list(
  list(p = 2.0, xi = 1.0,  name = "Normal (p=2, xi=1.0)"),         # should pass: SGED with nu=2, xi=1 is exactly the normal distribution
  list(p = 2.0, xi = 1.65, name = "Skewed Normal (p=2, xi=1.65)"),  # should fail: same shape but with skewness
  list(p = 1.5, xi = 1.0,  name = "Heavy tails (p=1.5, xi=1.0)")   # should fail: heavier-than-normal tails
)

for (config_item in test_configs) {
  # Draw 5000 SGED samples for this test configuration
  sample     <- fGarch::rsged(5000, mean = 0, sd = 1,
                              nu = config_item$p,   # shape parameter
                              xi = config_item$xi)  # skewness parameter
  
  sample_std <- (sample - mean(sample)) / sd(sample)  # standardise to zero mean and unit variance before normality tests
  
  sw_test <- shapiro.test(sample_std)          # Shapiro-Wilk test: powerful for n < 5000; p > 0.05 = evidence of normality
  ad_test <- nortest::ad.test(sample_std)      # Anderson-Darling test: sensitive to tail behaviour
  ks_test <- ks.test(sample_std, "pnorm")      # Kolmogorov-Smirnov test against the standard normal CDF
  
  # Store results as a one-row data frame and append to the list
  normality_results[[length(normality_results) + 1]] <- data.frame(
    config                = config_item$name,
    p                     = config_item$p,
    xi                    = config_item$xi,
    shapiro_wilk_pval     = sw_test$p.value,    # p-value from Shapiro-Wilk
    anderson_darling_pval = ad_test$p.value,    # p-value from Anderson-Darling
    ks_pval               = ks_test$p.value,    # p-value from KS test
    passes_all = (sw_test$p.value > 0.05) && (ad_test$p.value > 0.05) && (ks_test$p.value > 0.05)  # TRUE only if all three tests pass
  )
  
  status <- if (normality_results[[length(normality_results)]]$passes_all) "✓ PASS" else "✗ FAIL"
  log_msg(sprintf("  %s: %s", config_item$name, status))
}

normality_df <- do.call(rbind, normality_results)               # stack all test result rows into one data frame
norm_file    <- file.path(tables_dir, "normality_validation.csv")  # output file path
write.csv(normality_df, file = norm_file, row.names = FALSE)    # save to CSV
log_msg(sprintf("Saved: %s", norm_file))

# =============================================================================
# SECTION 9: SUMMARY OUTPUT
# =============================================================================

log_msg("SECTION 9: Final summary and results...", "SUMMARY")

message("\n╔════════════════════════════════════════════════════════════════╗")
message("║                    ANALYSIS COMPLETE                          ║")
message("╚════════════════════════════════════════════════════════════════╝\n")

message("CONFIGURATION SUMMARY:")
message(sprintf("  Sample size (n):          %d", config$sample_size))
message(sprintf("  Monte Carlo repetitions:  %d", config$n_repetitions))
message(sprintf("  Parameter combinations:   %d", nrow(parameter_grid)))
message(sprintf("  Total observations:       %d", nrow(all_results_df)))
message("")

message("TOP 5 BEST PARAMETER COMBINATIONS BY BENFORD COMPLIANCE:\n")

for (digit_type in c("first", "second", "joint")) {
  dt_best <- best_combos[best_combos$digit_type == digit_type, ]
  if (nrow(dt_best) > 0) {
    message(sprintf("├─ %s DIGIT:", toupper(substr(digit_type, 1, 1))))
    for (i in seq_len(nrow(dt_best))) {
      row <- dt_best[i, ]
      message(sprintf("│  Rank %d: xi=%.2f, p=%.2f | MAD=%.5f | χ²=%.2f | Score=%.3f",
                      row$rank, row$xi, row$p, row$mad_mean, 
                      row$chi_sq_mean, row$combined_score))
    }
    message("│")
  }
}

message("NORMALITY VALIDATION RESULTS:\n")
for (i in seq_len(nrow(normality_df))) {
  row <- normality_df[i, ]
  status <- if (row$passes_all) "✓ PASS" else "✗ FAIL"
  message(sprintf("  %s: %s (SW p=%.3f, AD p=%.3f, KS p=%.3f)",
                  row$config, status, row$shapiro_wilk_pval, 
                  row$anderson_darling_pval, row$ks_pval))
}

message("\nOUTPUT FILES:\n")
message(sprintf("  Raw data:              %s", raw_file))
message(sprintf("  Rankings:              %s", best_file))
message(sprintf("  NPC comparison:        %s", npc_comp_file))
message(sprintf("  Chi-Square comparison: %s", chi_sq_comp_file))
message(sprintf("  Normality:             %s", norm_file))
message("")
message("  LaTeX comparison tables (importable):")
message(sprintf("    - %s", file.path(config$output_root, "tables", "best_parameter_combinations_npc_comparison.tex")))
message(sprintf("    - %s", file.path(config$output_root, "tables", "best_parameter_combinations_chi_square_comparison.tex")))
message("")
message("  Sign-split digit summaries:")
for (sc_key in c("pos", "neg")) {
  for (dt in c("first", "second", "joint")) {
    message(sprintf("    - %s",
      file.path(config$output_root, "tables",
                sprintf("%s_digit_summary_%s.tex", dt, sc_key))))
  }
}
message("")

message("INTERPRETATION GUIDE:")
message("  • MAD = Mean Absolute Deviation from Benford")
message("    - Lower MAD = better compliance")
message("    - Typical: 0.001-0.015 (lower is better)")
message("")
message("  • χ² = Chi-Square statistic")
message("    - p-value > 0.05 = compliant with Benford")
message("")
message("  • Combined Score = 50% MAD + 50% χ²")
message("    - Lower score = better overall compliance")
message("    - Rank 1 = best compliance")
message("")
message("  • NPC = Nonparametric Combination test")
message("    - Global test combining first/second/joint digit tests")
message("    - Higher p-value = better Benford compliance")
message("    - Accounts for dependence between digit types")
message("")
message("  • Sign-Split Comparison Tables")
message("    - Combined: All values (positive + negative)")
message("    - Positive: Only positive subsample")
message("    - Negative: Only negative subsample")
message("    - Rejection rates shown as percentages")
message("")
message("  • Normality Tests (p=2, xi=1.0)")
message("    - Should PASS (p > 0.05) when approaching Normal")
message("    - Should FAIL (p < 0.05) for non-Normal SGED")
message("")

message("═══════════════════════════════════════════════════════════════\n")

log_msg("Pipeline execution completed successfully", "SUCCESS")
log_msg(sprintf("Total execution time logged in: %s", Sys.time()))

# =============================================================================
# END OF UNIFIED PIPELINE
# =============================================================================

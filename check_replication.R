# check_replication.R
# Quick check (a few minutes) that the simulation code reproduces the archived results.
#
# It reruns the first five Monte Carlo replications of the first grid cell, (xi, nu) = (0.25, 0.25),
# under each random-number generator kind and compares them with the first five rows of
# outputs/raw/sged_benford_unified.csv.xz. Because every replication is seeded from the master seed
# and its own stream ID, these five rows are identical to the ones produced in the full
# 400-cell run.
#
# Usage (from the repository root):  Rscript check_replication.R
# The script reports which rng_kind reproduces the archive; use that value for a full rerun.

archive <- file.path("outputs", "raw", "sged_benford_unified.csv.xz")
if (!file.exists(archive)) archive <- file.path("outputs", "raw", "sged_benford_unified.csv")
if (!file.exists(archive)) stop("Archived results not found in outputs/raw/")

reference <- read.csv(archive, nrows = 5, stringsAsFactors = FALSE)
stopifnot(all(reference$xi == 0.25), all(reference$p == 0.25), all(reference$repetition == 1:5))

rscript <- file.path(R.home("bin"), "Rscript")
stat_cols <- setdiff(names(reference), c("mu", "sigma", "xi", "p", "repetition"))
matched <- character(0)

for (kind in c("lecuyer", "mt")) {
  outdir <- file.path(tempdir(), paste0("check_", kind))
  args <- c("benford_sged_unified.R", "n=10000", "repetitions=5", "n_perm=500",
            "p_values=0.25", "xis=0.25", "seed=20240926", "cores=1",
            "test_mode=FALSE", "verbose=FALSE", paste0("rng_kind=", kind),
            paste0("outdir=", outdir))
  cat(sprintf("Running rng_kind=%s ...\n", kind))
  # Later sections of the main script expect a full grid and may stop with an error on this
  # one-cell run; only the raw CSV, written before those sections, is needed here.
  suppressWarnings(system2(rscript, args, stdout = FALSE, stderr = FALSE))

  rerun_file <- file.path(outdir, "raw", "sged_benford_unified.csv")
  if (!file.exists(rerun_file)) {
    cat(sprintf("  rng_kind=%s: the simulation did not produce output (check that fGarch is installed)\n", kind))
    next
  }
  rerun <- read.csv(rerun_file, stringsAsFactors = FALSE)
  rerun <- rerun[order(rerun$repetition), ]
  max_diff <- max(abs(as.matrix(rerun[, stat_cols]) - as.matrix(reference[, stat_cols])), na.rm = TRUE)
  ok <- isTRUE(max_diff < 1e-8)
  cat(sprintf("  rng_kind=%s: largest absolute difference from archive = %.3g -> %s\n",
              kind, max_diff, if (ok) "MATCH" else "no match"))
  if (ok) matched <- c(matched, kind)
}

cat("\n")
if (length(matched)) {
  cat(sprintf("The archived results are reproduced with rng_kind=%s.\n", matched[1]))
} else {
  cat("Neither generator reproduced the archive exactly. Check the R and fGarch versions listed in the README.\n")
}
cat("\nSession information for the record:\n")
print(sessionInfo())

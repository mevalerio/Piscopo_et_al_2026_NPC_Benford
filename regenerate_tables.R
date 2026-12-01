#!/usr/bin/env Rscript

# =============================================================================
# REGENERATE TABLES FROM RAW RESULTS
# =============================================================================
# Fast standalone script to regenerate all LaTeX tables from saved raw data
# 
# Usage:
#   Rscript regenerate_tables.R outdir=outputs
#   Rscript regenerate_tables.R  (uses default "outputs")
#
# This script:
#   1. Loads the raw CSV from outputs/raw/sged_benford_unified.csv
#   2. Recomputes all summary statistics
#   3. Regenerates all LaTeX tables and comparison tables
#   4. Takes ~10-30 seconds (vs ~minutes/hours for full simulation)
#
# =============================================================================

message("\n╔════════════════════════════════════════════════════════════════╗")
message("║     REGENERATE TABLES FROM RAW RESULTS                        ║")
message("║     Lightweight table-only pipeline                          ║")
message("╚════════════════════════════════════════════════════════════════╝\n")

# Clear workspace
rm(list = ls())
gc()

# Load required packages
packages <- c("xtable")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
  library(pkg, character.only = TRUE)
}

# =============================================================================
# CONFIGURATION & LOGGING
# =============================================================================

# Parse command-line arguments
cli_args <- commandArgs(trailingOnly = TRUE)
cli_values <- list()
if (length(cli_args) > 0) {
  for (token in cli_args) {
    if (grepl("=", token, fixed = TRUE)) {
      parts <- strsplit(token, "=", fixed = TRUE)[[1]]
      key   <- parts[1]
      value <- parts[2]
      cli_values[[key]] <- value
    }
  }
}

# Configuration
config <- list(
  output_root = if ("outdir" %in% names(cli_values)) cli_values[["outdir"]] else "outputs",
  verbose = TRUE
)

# Helper: timestamped logging
log_msg <- function(msg, level = "INFO") {
  if (config$verbose) {
    timestamp <- format(Sys.time(), "%H:%M:%S")
    cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg))
  }
}

log_msg("Regenerate tables pipeline starting...", "START")
log_msg(sprintf("Output directory: %s", config$output_root), "CONFIG")

# =============================================================================
# LOAD RAW DATA
# =============================================================================

log_msg("SECTION 1: Loading raw results data...", "LOAD")

raw_file <- file.path(config$output_root, "raw", "sged_benford_unified.csv")
if (!file.exists(raw_file) && file.exists(paste0(raw_file, ".xz"))) {
  raw_file <- paste0(raw_file, ".xz")  # archived copy in the repository; read.csv() decompresses .xz transparently
}

if (!file.exists(raw_file)) {
  stop(sprintf("ERROR: Raw data file not found: %s\nPlease run the main simulation first.", raw_file))
}

all_results_df <- read.csv(raw_file, stringsAsFactors = FALSE)
log_msg(sprintf("Loaded raw data: %d rows, %d columns", nrow(all_results_df), ncol(all_results_df)))

# Display column names for debugging
log_msg(sprintf("Columns: %s", paste(head(names(all_results_df), 10), collapse=", ")))

# Verify required columns (schema produced by benford_sged_unified.R)
required_cols <- c("xi", "p", "first_chi_sq", "first_mad", "first_p_perm",
                   "npc_p_perm", "second_chi_sq", "second_mad", "joint_chi_sq", "joint_mad")
missing <- setdiff(required_cols, names(all_results_df))
if (length(missing) > 0) {
  stop(sprintf("ERROR: Missing required columns: %s", paste(missing, collapse=", ")))
}

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Helper: construct column name for given digit type and metric
col_name <- function(digit_type, metric, suffix = "") {
  paste0(digit_type, "_", metric, suffix)
}

# Summarise by digit type
summarise_digit <- function(df, digit_type, suffix = "") {
  data.frame(
    xi            = df$xi[1],
    p             = df$p[1],
    chi_sq_mean   = mean  (df[[col_name(digit_type, "chi_sq",  suffix)]], na.rm = TRUE),
    chi_sq_sd     = sd    (df[[col_name(digit_type, "chi_sq",  suffix)]], na.rm = TRUE),
    p_asymp_median = median(df[[col_name(digit_type, "p_asymp", suffix)]], na.rm = TRUE),
    p_perm_median = median(df[[col_name(digit_type, "p_perm",  suffix)]], na.rm = TRUE),
    mad_mean      = mean  (df[[col_name(digit_type, "mad",     suffix)]], na.rm = TRUE),
    mad_sd        = sd    (df[[col_name(digit_type, "mad",     suffix)]], na.rm = TRUE)
  )
}

# Summarise NPC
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

# Export LaTeX digit summary table
export_digit_summary_tex <- function(df, digit_label, sign_label, file_path) {
  out    <- df[order(df$chi_sq_mean), ]
  out    <- head(out, 10)
  tex_df <- data.frame(
    xi_val = formatC(out$xi,            format = "f", digits = 2),
    nu_val = formatC(out$p,             format = "f", digits = 2),
    ChiSq  = formatC(out$chi_sq_mean,   format = "f", digits = 2),
    pPerm  = formatC(out$p_perm_median, format = "f", digits = 4),
    MAD    = formatC(out$mad_mean,      format = "f", digits = 5)
  )
  colnames(tex_df) <- c("$\\xi$", "$\\nu$", "$\\chi^2$", "pPerm", "MAD")
  cap <- sprintf(
    "Top 10 parameter combinations for %s digit --- %s values (ranked by Chi-Square). Permutation p-values for Pearson's $\\chi^2$ (pPerm) and MAD reported. Parameters: $\\xi$ (skewness), $\\nu$ (shape).",
    digit_label, sign_label
  )
  lbl <- sprintf("tab:%s_digit_summary_%s", digit_label, tolower(sign_label))
  tbl <- xtable::xtable(tex_df, caption = cap, label = lbl, digits = NULL)
  print(tbl,
        include.rownames  = FALSE,
        floating          = TRUE,
        table.placement   = "ht",
        caption.placement = "top",
        sanitize.text.function = function(x) {x},
        file              = file_path)
  log_msg(sprintf("Saved: %s", file_path))
}

# =============================================================================
# SECTION 2: AGGREGATION & RANKING
# =============================================================================

log_msg("SECTION 2: Aggregating results by parameter combination...", "ANALYSIS")

summary_split <- split(all_results_df, 
                       list(all_results_df$xi, all_results_df$p),
                       drop = TRUE)

# Compute summaries for all three digit types
digit_summaries <- list()
for (digit_type in c("first", "second", "joint")) {
  summary_rows <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "")
  digit_summaries[[digit_type]] <- do.call(rbind, summary_rows)
}

log_msg(sprintf("Aggregation complete for %d parameter combinations", nrow(digit_summaries$first)))

# Sign-split aggregation
digit_summaries_pos <- list()
digit_summaries_neg <- list()
for (digit_type in c("first", "second", "joint")) {
  summary_rows_pos <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "_pos")
  summary_rows_neg <- lapply(summary_split, summarise_digit, digit_type = digit_type, suffix = "_neg")
  digit_summaries_pos[[digit_type]] <- do.call(rbind, summary_rows_pos)
  digit_summaries_neg[[digit_type]] <- do.call(rbind, summary_rows_neg)
}
log_msg("Sign-split aggregation complete")

# NPC aggregation
npc_summary     <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = ""))
npc_summary_pos <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = "_pos"))
npc_summary_neg <- do.call(rbind, lapply(summary_split, summarise_npc, suffix = "_neg"))
log_msg("NPC aggregation complete")

# =============================================================================
# SECTION 3: EXPORT DIGIT SUMMARY TABLES
# =============================================================================

log_msg("SECTION 3: Exporting digit summary LaTeX tables...", "EXPORT")

tables_dir <- file.path(config$output_root, "tables")
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

# Export sign-split tables (positive/negative)
sign_cfg <- list(
  list(key = "pos", label = "positive", summaries = digit_summaries_pos),
  list(key = "neg", label = "negative", summaries = digit_summaries_neg)
)
for (sc in sign_cfg) {
  for (digit_type in c("first", "second", "joint")) {
    out_file <- file.path(tables_dir, sprintf("%s_digit_summary_%s.tex", digit_type, sc$key))
    export_digit_summary_tex(
      df          = sc$summaries[[digit_type]],
      digit_label = digit_type,
      sign_label  = sc$label,
      file_path   = out_file
    )
  }
}
log_msg("Sign-split tables exported (positive and negative)")

# Export combined tables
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
  out_file <- file.path(tables_dir, sprintf("%s_digit_summary.tex", digit_type))
  print(tbl,
        include.rownames  = FALSE,
        floating          = TRUE,
        table.placement   = "ht",
        caption.placement = "top",
        sanitize.text.function = function(x) {x},
        file              = out_file)
  log_msg(sprintf("Saved: %s", out_file))
}

# =============================================================================
# SECTION 4: RANKING COMPARISON TABLES
# =============================================================================

log_msg("SECTION 4: Creating ranking comparison tables (Chi-Square vs MAD)...", "EXPORT")

for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries[[digit_type]]
  
  df_chi <- df[order(df$chi_sq_mean), ]
  df_chi <- head(df_chi, 5)
  
  df_mad <- df[order(df$mad_mean), ]
  df_mad <- head(df_mad, 5)
  
  out_file <- file.path(tables_dir, sprintf("ranking_comparison_%s_digit.tex", digit_type))
  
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
  
  for (i in 1:5) {
    chi_params <- sprintf("$(%.2f, %.2f)$", df_chi$xi[i], df_chi$p[i])
    chi_value <- sprintf("$%.2f$", df_chi$chi_sq_mean[i])
    mad_params <- sprintf("$(%.2f, %.2f)$", df_mad$xi[i], df_mad$p[i])
    mad_value <- sprintf("$%.5f$", df_mad$mad_mean[i])
    
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s & %s \\\\", chi_params, chi_value, mad_params, mad_value))
  }
  
  tex_lines <- c(tex_lines,
    "\\end{tabular}",
    "\\end{table}",
    ""
  )
  
  writeLines(tex_lines, out_file)
  log_msg(sprintf("Saved: %s", out_file))
}

# =============================================================================
# SECTION 5: NPC COMPARISON TABLES
# =============================================================================

log_msg("SECTION 5: Creating NPC comparison tables...", "EXPORT")

# NPC ranking
npc_ranking_df <- npc_summary
npc_ranking_df$rank <- rank(-npc_ranking_df$npc_p_median)
npc_ranking_df <- npc_ranking_df[order(npc_ranking_df$rank), ]

npc_tex_df <- data.frame(
  Rank = seq_len(min(10, nrow(npc_ranking_df))),
  xi_val = formatC(head(npc_ranking_df$xi, 10), format = "f", digits = 2),
  nu_val = formatC(head(npc_ranking_df$p, 10), format = "f", digits = 2),
  pNPC = formatC(head(npc_ranking_df$npc_p_median, 10), format = "f", digits = 4),
  RejectRate = formatC(head(npc_ranking_df$npc_reject_rate, 10), format = "f", digits = 3)
)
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
log_msg("Saved: best_parameter_combinations_npc.tex")

# NPC comparison table (combined/pos/neg)
npc_comparison <- merge(npc_summary, npc_summary_pos, by = c("xi", "p"), suffixes = c("_combined", "_pos"))
npc_comparison <- merge(npc_comparison, npc_summary_neg, by = c("xi", "p"))
names(npc_comparison)[names(npc_comparison) == "npc_p_median"] <- "npc_p_median_neg"
names(npc_comparison)[names(npc_comparison) == "npc_p_mean"] <- "npc_p_mean_neg"
names(npc_comparison)[names(npc_comparison) == "npc_reject_rate"] <- "npc_reject_rate_neg"

npc_comparison$rank <- rank(-npc_comparison$npc_p_median_combined)
npc_comparison <- npc_comparison[order(npc_comparison$rank), ]

npc_comparison_top10 <- head(npc_comparison, 10)

# Save CSV
write.csv(npc_comparison_top10, file = file.path(tables_dir, "best_parameter_combinations_npc_comparison.csv"), row.names = FALSE)

# Create LaTeX table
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
  sanitize.text.function = function(x) {x}
)
log_msg("Saved: best_parameter_combinations_npc_comparison.tex")

# =============================================================================
# SECTION 6: CHI-SQUARE COMPARISON TABLE
# =============================================================================

log_msg("SECTION 6: Creating chi-square comparison table...", "EXPORT")

# Compute ranking for best combinations
ranking_df <- data.frame()
for (digit_type in c("first", "second", "joint")) {
  df <- digit_summaries[[digit_type]]
  chi_sq_norm <- df$chi_sq_mean / max(df$chi_sq_mean, na.rm = TRUE)
  mad_norm <- df$mad_mean / max(df$mad_mean, na.rm = TRUE)
  df$combined_score <- 0.5 * chi_sq_norm + 0.5 * mad_norm
  df$rank <- rank(df$combined_score)
  df$digit_type <- digit_type
  ranking_df <- rbind(ranking_df, df)
}

# Average chi-square across digit types
chi_sq_combined <- aggregate(cbind(chi_sq_mean, mad_mean) ~ xi + p, 
                             data = ranking_df, 
                             FUN = mean)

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

chi_sq_comparison <- merge(chi_sq_combined, chi_sq_pos, by = c("xi", "p"), suffixes = c("_combined", "_pos"))
chi_sq_comparison <- merge(chi_sq_comparison, chi_sq_neg, by = c("xi", "p"))
names(chi_sq_comparison)[names(chi_sq_comparison) == "chi_sq_mean"] <- "chi_sq_mean_neg"
names(chi_sq_comparison)[names(chi_sq_comparison) == "mad_mean"] <- "mad_mean_neg"

chi_sq_comparison$rank <- rank(chi_sq_comparison$chi_sq_mean_combined)
chi_sq_comparison <- chi_sq_comparison[order(chi_sq_comparison$rank), ]

chi_sq_comparison_top10 <- head(chi_sq_comparison, 10)

# Save CSV
write.csv(chi_sq_comparison_top10, file = file.path(tables_dir, "best_parameter_combinations_chi_square_comparison.csv"), row.names = FALSE)

# Create LaTeX table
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
  sanitize.text.function = function(x) {x}
)
log_msg("Saved: best_parameter_combinations_chi_square_comparison.tex")

# =============================================================================
# FINAL SUMMARY
# =============================================================================

message("\n╔════════════════════════════════════════════════════════════════╗")
message("║              TABLE REGENERATION COMPLETE                      ║")
message("╚════════════════════════════════════════════════════════════════╝\n")

message("SUMMARY:")
message(sprintf("  Input:  %s", raw_file))
message(sprintf("  Output: %s/tables/", config$output_root))
message("")
message("GENERATED FILES:")
message("  ✓ Digit summary tables (combined, positive, negative)")
message("  ✓ Ranking comparison tables (Chi-Square vs MAD)")
message("  ✓ NPC ranking and comparison tables")
message("  ✓ Chi-square comparison table")
message("")
log_msg("All tables regenerated successfully!", "SUCCESS")

# =============================================================================
# utils_analysis.R - Shared analysis functions
# =============================================================================
# Input:  None
# Output: None
#
# Description: Contains common utility functions for statistical modeling and
# hypothesis testing (e.g., fit_lme_and_contrasts) used across the pipeline.
# =============================================================================


library(readr)
library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(emmeans)
emm_options(lmer.df = "satterthwaite")
library(ggplot2)
library(ggpubr)


# =============================================================================
# Outlier removal
# =============================================================================

#' Remove outlier trials per participant.
#'
#' Unlike the original version, this function preserves ALL columns in the
#' returned data frame. Only rows (trials) are removed.
#'
#' @param df        Data frame with trial-level data.
#' @param id_col    Participant ID column (unquoted).
#' @param value_col Dependent variable column (unquoted).
#' @param k         SD threshold for per-participant outlier removal
#'                  (default 100 = effectively no removal).
#' @param limits    Absolute bounds: NULL (none), scalar (symmetric), or
#'                  c(lower, upper).
#' @return Filtered data frame with all original columns intact.
remove_outliers_by_id <- function(df, id_col, value_col, k = 100,
                                  limits = NULL) {

  # Drop rows with NA / NaN in the DV

  df_clean <- df %>%
    filter(!is.na({{ value_col }}), !is.nan({{ value_col }}))

  # Apply absolute limits if provided
  if (!is.null(limits)) {
    if (length(limits) == 1) {
      df_clean <- df_clean %>%
        filter(abs({{ value_col }}) <= limits)
    } else if (length(limits) == 2) {
      df_clean <- df_clean %>%
        filter({{ value_col }} >= limits[1], {{ value_col }} <= limits[2])
    } else {
      stop("limits must be NULL, length 1, or length 2 (lower, upper)")
    }
  }

  # Remove per-participant outliers beyond k SD from individual mean
  df_clean %>%
    group_by({{ id_col }}) %>%
    mutate(
      .mean_val = mean({{ value_col }}, na.rm = TRUE),
      .sd_val   = sd({{ value_col }},   na.rm = TRUE),
      .z        = ({{ value_col }} - .mean_val) / .sd_val
    ) %>%
    ungroup() %>%
    filter(abs(.z) <= k | is.na(.z)) %>%
    select(-.mean_val, -.sd_val, -.z)
}

#' Return PIDs with too few valid trials in any condition.
#'
#' @param subj_means Output of compute_subj_means().
#' @param k          Minimum number of trials required per condition.
#' @return Character vector of PIDs to exclude.
outlier_list <- function(subj_means, k = 3) {
  subj_means %>%
    filter(n <= k) %>%
    pull(PID) %>%
    unique()
}

# =============================================================================
# Subject-level summary statistics
# =============================================================================

#' Per-participant, per-condition descriptive statistics.
compute_subj_means <- function(df, id_col, value_col) {
  df %>%
    group_by({{ id_col }}, type) %>%
    summarise(
      mean = mean({{ value_col }}, na.rm = TRUE),
      n    = sum(!is.na({{ value_col }})),
      sd   = sd({{ value_col }},   na.rm = TRUE),
      se   = sd / sqrt(n),
      .groups = "drop"
    )
}

# =============================================================================
# Significance testing helpers
# =============================================================================

#' Build a significance data frame from an LME model.
#'
#' Computes Tukey-corrected pairwise contrasts via emmeans and adds star
#' labels + numeric x-positions for bracket plotting.
make_sig_df <- function(mdl, adjust_method = "tukey") {

  type_levels <- c("uncued_switch", "cued_switch", "no_switch")

  p_val <- as.data.frame(
    contrast(emmeans(mdl, ~ type), "pairwise", adjust = adjust_method)
  )

  p_val %>%
    mutate(
      # Numeric x positions for significance brackets
      x1 = match(
        sapply(strsplit(as.character(contrast), " - "), `[`, 1),
        type_levels
      ),
      x2 = match(
        sapply(strsplit(as.character(contrast), " - "), `[`, 2),
        type_levels
      ),
      # Star labels
      label = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        TRUE            ~ NA_character_
      )
    )
}

#' Pretty-print a significance table to the console.
print_sig_df <- function(sig_df, digits = 2) {
  out <- sig_df %>%
    transmute(
      contrast  = contrast,
      estimate  = round(estimate, digits),
      SE        = round(SE, digits),
      df        = round(df, digits),
      t.value   = round(t.ratio, digits),
      p.value   = round(p.value, 3),
      label     = label
    )
  print(out, row.names = FALSE)
  invisible(out)
}


# =============================================================================
# Saving helpers
# =============================================================================

#' Save model summary, EMMs, and pairwise contrasts to a text file.
save_model_results <- function(model, name, stats_dir = "stats") {
  dir.create(stats_dir, showWarnings = FALSE, recursive = TRUE)
  filepath <- file.path(stats_dir, paste0(name, ".txt"))

  sink(filepath)
  cat("Model Results:", name, "\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
  cat(strrep("=", 60), "\n\n")

  cat("MODEL SUMMARY\n")
  cat(strrep("-", 40), "\n")
  sum_obj <- summary(model, ddf = "Satterthwaite")
  for (i in 1:ncol(sum_obj$coefficients)) {
    if (colnames(sum_obj$coefficients)[i] == "Pr(>|t|)") {
      sum_obj$coefficients[, i] <- round(sum_obj$coefficients[, i], 3)
    } else {
      sum_obj$coefficients[, i] <- round(sum_obj$coefficients[, i], 2)
    }
  }
  print(sum_obj)

  cat("\n\nN (VALID TRIALS) PER CONDITION\n")
  cat(strrep("-", 40), "\n")
  n_df <- as.data.frame(table(model.frame(model)$type))
  colnames(n_df) <- c("type", "N")
  print(n_df, row.names = FALSE)

  cat("\n\nESTIMATED MARGINAL MEANS\n")
  cat(strrep("-", 40), "\n")
  emm_df <- as.data.frame(emmeans(model, ~ type)) %>%
    mutate_if(is.numeric, ~ round(., 2))
  print(emm_df, row.names = FALSE)

  cat("\n\nPAIRWISE CONTRASTS (Tukey-adjusted)\n")
  cat(strrep("-", 40), "\n")
  cont_df <- as.data.frame(contrast(emmeans(model, ~ type), "pairwise", adjust = "tukey")) %>%
    mutate(
      estimate = round(estimate, 2),
      SE = round(SE, 2),
      df = round(df, 2),
      t.value = round(t.ratio, 2),
      p.value = round(p.value, 3)
    ) %>%
    select(contrast, estimate, SE, df, t.value, p.value)
  print(cont_df, row.names = FALSE)
  sink()

  message("Model results saved to: ", filepath)
}


# =============================================================================
# pupil_1_preprocess_epochs.R - Clean pupil size epoch data
# =============================================================================
# Input:  ET_data/SD_leye_pupilEpoch_raw.csv
#         ET_data/SD_leye_pupil500to1000_clean.csv
# Output: ET_data/SD_leye_pupilEpoch_clean.csv
#         ET_data/SD_leye_pupil500to1000_clean.csv (appended)
#
# Description: Processes raw pupil size time-series. Filters filler trials,
# recodes conditions, and applies linear interpolation. Computes two
# trial-level pupil dilation measures and appends them to the trial CSV:
#   pupil_pct  - mean % change from baseline in a late window (750-1000 ms)
#   pupil_max  - peak % change from baseline within 400-1000 ms, after
#                50 ms Gaussian smoothing (25 samples at 500 Hz)
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root
source("utils_plotting.R")  # for smooth_na_gaussian


# =============================================================================
# Helper: linear interpolation for short NA gaps
# =============================================================================

#' Interpolate short NA gaps bounded by valid values on both sides.
#'
#' @param x       Numeric vector (the signal).
#' @param max_gap Maximum gap length (in samples) to interpolate.
#' @return Numeric vector with short gaps filled via linear interpolation.
interp_short_gaps_strict <- function(x, max_gap) {
  n     <- length(x)
  is_na <- is.na(x)
  if (!any(is_na)) return(x)

  r   <- rle(is_na)
  idx <- rep(seq_along(r$lengths), r$lengths)

  x_filled <- x
  na_runs  <- which(r$values)

  for (i in na_runs) {
    gap_len <- r$lengths[i]
    run_idx <- which(idx == i)

    # Only fill short gaps
    if (gap_len <= max_gap) {
      left_idx  <- min(run_idx) - 1
      right_idx <- max(run_idx) + 1

      # Must have valid bounds on both sides
      if (left_idx >= 1 && right_idx <= n &&
          !is.na(x[left_idx]) && !is.na(x[right_idx])) {
        y0 <- x[left_idx]
        y1 <- x[right_idx]
        t  <- seq_len(gap_len) / (gap_len + 1)
        x_filled[run_idx] <- y0 + t * (y1 - y0)
      }
    }
  }

  return(x_filled)
}

#' Apply short-gap interpolation per trial.
#'
#' @param data        Data frame with time-series pupil data.
#' @param max_gap_ms  Maximum gap to interpolate, in milliseconds.
#' @param bin_ms      Time bin width in ms (default 2 ms for 500 Hz).
#' @param size_col    Name of the raw pupil size column.
#' @param time_col    Name of the time column.
#' @param subj_col    Name of the participant ID column.
#' @param cond_col    Name of the condition column.
#' @param trial_col   Name of the trial ID column.
#' @param out_col     Name of the output (imputed) column.
#' @return Data frame with an added imputed size column.
impute_short_na_gaps <- function(data,
                                 max_gap_ms,
                                 bin_ms    = 2,
                                 size_col  = "size",
                                 time_col  = "time_ms",
                                 subj_col  = "PID",
                                 cond_col  = "type",
                                 trial_col = "trial_ID",
                                 out_col   = "size_imp") {

  max_gap_samples <- ceiling(max_gap_ms / bin_ms)

  data %>%
    group_by(.data[[subj_col]],
             .data[[cond_col]],
             .data[[trial_col]]) %>%
    mutate(
      !!out_col := interp_short_gaps_strict(
        .data[[size_col]],
        max_gap = max_gap_samples
      )
    ) %>%
    ungroup()
}

# =============================================================================
# Load and preprocess
# =============================================================================

p_df <- read_csv("ET_data/SD_leye_pupilEpoch_raw.csv") %>%
  filter(type != 4) %>%
  mutate(
    type = case_when(
      type == 1 ~ "switch",
      type == 2 ~ "cued_switch",
      type == 3 ~ "no_switch"
    )
  ) %>%
  mutate(type = factor(type, levels = c("switch", "cued_switch", "no_switch")))

# Rename event column to "size" (raw pupil size)
p_df$size <- p_df$event

# Truncate PID
p_df$PID <- substr(p_df$PID, 1, 4)

# Build trial ID and select columns
p_df <- p_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n, sep = "_")) %>%
  select(PID, sn_n, trial_ID, type, time_ms, size)

# =============================================================================
# Interpolate short NA gaps (≤ 1000 ms ≈ 500 samples at 2 ms bins)
# =============================================================================

df_pupil_imp <- impute_short_na_gaps(
  p_df,
  max_gap_ms = 1000,
  bin_ms     = 2,
  out_col    = "size_imp"
)

# Quick sanity check: how many values were changed?
summary(p_df$size - df_pupil_imp$size_imp)

# ---- Save ----
write.csv(df_pupil_imp, "ET_data/SD_leye_pupilEpoch_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_pupilEpoch_clean.csv")

# =============================================================================
# Extract trial-level pupil dilation and append to trial dataset
# =============================================================================

# ---- Smoothing for feature extraction: 50 ms Gaussian (25 samples at 500 Hz)
# This is a standard kernel width for pupil feature extraction
# (van der Wel & van Steenbergen, 2018, Psychophysiology).
SOOTH_SPAN_FEAT <- 25

message("Computing trial-level pupil measures...")

pupil_trials <- df_pupil_imp %>%
  arrange(PID, type, trial_ID, time_ms) %>%
  group_by(PID, type, trial_ID) %>%
  mutate(
    size_smooth = smooth_na_gaussian(size_imp, span = SOOTH_SPAN_FEAT)
  ) %>%
  summarise(
    # Baseline: mean of smoothed signal in pre-stimulus window
    baseline      = mean(size_smooth[time_ms >= -100 & time_ms <  0],   na.rm = TRUE),
    # Late-window mean (750-1000 ms)
    mean_750_1000 = mean(size_smooth[time_ms >= 750  & time_ms <= 1000], na.rm = TRUE),
    # Peak amplitude (absolute) and latency within 400-1000 ms
    peak_smooth   = max( size_smooth[time_ms >= 400  & time_ms <= 1000], na.rm = TRUE),
    pupil_lat     = {
      idx <- time_ms >= 400 & time_ms <= 1000 & !is.na(size_smooth)
      if (any(idx)) time_ms[idx][which.max(size_smooth[idx])] else NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(
    pupil_pct  = 100 * (mean_750_1000 - baseline) / baseline,  # window mean, %
    pupil_maxp = 100 * (peak_smooth   - baseline) / baseline,  # peak, %
    pupil_max  = peak_smooth,                                   # peak, absolute units
    # Guard: replace Inf/NaN (e.g. baseline == 0, or all-NA window) with NA
    pupil_pct  = ifelse(is.finite(pupil_pct),  pupil_pct,  NA_real_),
    pupil_lat  = ifelse(is.finite(pupil_maxp), pupil_lat,  NA_real_),
    pupil_maxp = ifelse(is.finite(pupil_maxp), pupil_maxp, NA_real_),
    pupil_max  = ifelse(is.finite(pupil_max),  pupil_max,  NA_real_)
  ) %>%
  select(trial_ID, pupil_pct, pupil_max, pupil_maxp, pupil_lat)

# Load existing trial-level data
trial_df <- read_csv("ET_data/SD_leye_pupil500to1000_clean.csv", show_col_types = FALSE)

# Explicitly clear MATLAB columns before overwriting with R values
# (ensures no MATLAB leftovers even if the join fails to match a trial)
trial_df <- trial_df %>%
  mutate(across(any_of(c("pupil_max", "pupil_maxp", "pupil_max_lat")), ~NA_real_))

# Drop all columns to be replaced (cleared MATLAB originals + any previous R run)
trial_df <- trial_df %>%
  select(-any_of(c("pupil_pct", "pupil_max", "pupil_maxp", "pupil_max_lat", "pupil_lat")))

# Join and set measures to NA for blink-contaminated trials
trial_df <- trial_df %>%
  left_join(pupil_trials, by = "trial_ID") %>%
  mutate(
    pupil_pct  = ifelse(bk_during_trial == 1, NA, pupil_pct),
    pupil_max  = ifelse(bk_during_trial == 1, NA, pupil_max),
    pupil_maxp = ifelse(bk_during_trial == 1, NA, pupil_maxp),
    pupil_lat  = ifelse(bk_during_trial == 1, NA, pupil_lat)
  )

write.csv(trial_df, "ET_data/SD_leye_pupil500to1000_clean.csv", row.names = FALSE)
message("Appended pupil_pct, pupil_max (abs), pupil_maxp (%), pupil_lat to ET_data/SD_leye_pupil500to1000_clean.csv")


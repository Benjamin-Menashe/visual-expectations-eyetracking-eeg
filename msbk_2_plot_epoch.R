# =============================================================================
# msbk_2_plot_epoch.R - Microsaccade & blink rate time-course plots
# =============================================================================
# Input:  ET_data/SD_leye_msbkEpoch_clean.zip
# Output: figs/ms_rate_*.png/rds, figs/bk_rate_*.png/rds
#
# Description: Plots smoothed event rates (microsaccade and blink) over time,
# applying Cousineau-Morey within-subject standard error ribbons.
# =============================================================================


rm(list = ls())
library(dplyr)
library(ggplot2)
library(readr)
library(ggpubr)

# setwd("path/to/repo") # Run from repository root

# Source shared Gaussian smoothing utilities
source("utils_plotting.R")

# =============================================================================
# Colour palette
# =============================================================================
type_colors <- c(
  switch      = "#E74C3C",
  cued_switch = "#F4D03F",
  no_switch   = "#69b3a2"
)

type_labels <- c(
  switch      = "Uncued\nswitch",
  cued_switch = "Cued\nswitch",
  no_switch   = "No\nswitch"
)

# =============================================================================
# Rate plotting function
# =============================================================================

#' Plot smoothed event rate from binary (0/1) time-series.
#'
#' Converts a binary event indicator to instantaneous rate (Hz), smooths with
#' a Gaussian kernel, and plots by condition with mean ± SE ribbons.
#'
#' @param data      Data frame with epoch-level binary event data.
#' @param span      Gaussian kernel width in samples.
#' @param bin_ms    Time bin width in ms (default 2 ms for 500 Hz).
#' @param colors    Named colour vector.
#' @param event_col Name of the binary event column (e.g. "ms_imp", "bk_imp").
#' @param xlim      Optional x-axis limits (ms).
#' @param norm      If TRUE, subtract pre-stimulus baseline (-100 to 0 ms).
#' @param se_type   "trial", "subject", or "Cousineau-Morey".
plot_smoothed_rate_from_binary <- function(data, span, bin_ms = 2,
                                           colors, time_col = "time_ms",
                                           event_col, subj_col = "PID",
                                           cond_col = "type", xlim = NULL,
                                           norm = FALSE,
                                           se_type = c("trial", "subject",
                                                        "Cousineau-Morey")) {
  se_type <- match.arg(se_type)

  # 1) Convert binary to instantaneous rate (Hz) and smooth per trial
  trial_rate <- data %>%
    mutate(rate_hz = .data[[event_col]] * 1000 / bin_ms) %>%
    arrange(.data[[subj_col]], .data[[cond_col]], .data[[time_col]]) %>%
    group_by(.data[[subj_col]], .data[[cond_col]], trial_ID) %>%
    mutate(rate_smooth = smooth_na_gaussian(rate_hz, span)) %>%
    ungroup()

  # Optional baseline normalisation at trial level
  if (norm && se_type == "trial") {
    trial_rate <- trial_rate %>%
      group_by(.data[[subj_col]], .data[[cond_col]], trial_ID) %>%
      mutate(
        baseline    = mean(rate_smooth[.data[[time_col]] >= -100 &
                                         .data[[time_col]] < 0],
                           na.rm = TRUE),
        rate_smooth = rate_smooth - baseline
      ) %>%
      ungroup()
  }

  # 2) Aggregate to subject × condition × time
  subj_rate <- trial_rate %>%
    group_by(.data[[subj_col]], .data[[cond_col]], .data[[time_col]]) %>%
    summarise(rate = mean(rate_hz, na.rm = TRUE), .groups = "drop") %>%
    arrange(.data[[subj_col]], .data[[cond_col]], .data[[time_col]]) %>%
    group_by(.data[[subj_col]], .data[[cond_col]]) %>%
    mutate(rate_smooth = smooth_na_gaussian(rate, span)) %>%
    ungroup()

  # Optional baseline normalisation at subject level
  if (norm && se_type != "trial") {
    subj_rate <- subj_rate %>%
      group_by(.data[[subj_col]], .data[[cond_col]]) %>%
      mutate(
        baseline    = mean(rate_smooth[.data[[time_col]] >= -100 &
                                         .data[[time_col]] < 0],
                           na.rm = TRUE),
        rate_smooth = rate_smooth - baseline
      ) %>%
      ungroup()
  }

  # 3) Summary statistics
  if (se_type == "trial") {
    summary_df <- trial_rate %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        mean_rate = mean(rate_smooth, na.rm = TRUE),
        se_rate   = sd(rate_smooth, na.rm = TRUE) /
                    sqrt(sum(!is.na(rate_smooth))),
        .groups = "drop"
      )

  } else if (se_type == "subject") {
    summary_df <- subj_rate %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        mean_rate = mean(rate_smooth, na.rm = TRUE),
        se_rate   = sd(rate_smooth, na.rm = TRUE) /
                    sqrt(sum(!is.na(rate_smooth))),
        .groups = "drop"
      )

  } else {
    # Cousineau–Morey within-subject SE
    mean_df <- subj_rate %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(mean_rate = mean(rate_smooth, na.rm = TRUE),
                .groups = "drop")

    n_cond     <- n_distinct(subj_rate[[cond_col]])
    correction <- sqrt(n_cond / (n_cond - 1))

    se_df <- subj_rate %>%
      group_by(.data[[subj_col]], .data[[time_col]]) %>%
      mutate(subj_mean = mean(rate_smooth, na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(rate_norm = rate_smooth - subj_mean) %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      mutate(grand_mean = mean(rate_norm, na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(rate_norm = rate_norm + grand_mean) %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        se_rate = sd(rate_norm, na.rm = TRUE) /
                  sqrt(sum(!is.na(rate_norm))) * correction,
        .groups = "drop"
      )

    summary_df <- left_join(mean_df, se_df, by = c(cond_col, time_col))
  }

  # 4) Plot
  p <- ggplot(
    summary_df,
    aes(x     = .data[[time_col]],
        y     = mean_rate,
        color = .data[[cond_col]],
        fill  = .data[[cond_col]])
  ) +
    geom_ribbon(aes(ymin = mean_rate - se_rate, ymax = mean_rate + se_rate),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 0.5) +
    scale_color_manual(values = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    scale_fill_manual(values  = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    labs(
      x     = "Time (ms)",
      y     = ifelse(norm, "Baseline-corrected rate (Hz)", "Rate (Hz)"),
      color = NULL, fill = NULL
    ) +
    theme_pubr(base_size = 8) +
    theme(axis.text.x = element_text(size = 8),
          axis.title  = element_text(size = 8))

  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim)

  return(p)
}

# =============================================================================
# Load data
# =============================================================================

df <- read_csv("ET_data/SD_leye_msbkEpoch_clean.zip") %>%
  mutate(type = factor(type, levels = c("switch", "no_switch", "cued_switch")))

# =============================================================================
# Microsaccade rate plots
# =============================================================================

# ---- Baseline-corrected rate ----
dir.create("figs", showWarnings = FALSE)
plt_ms_norm <- plot_smoothed_rate_from_binary(
  df, span = 100, colors = type_colors,
  event_col = "ms_imp", xlim = c(0, 600),
  norm = TRUE, se_type = "Cousineau-Morey"
)
plt_ms_norm
ggsave("figs/ms_rate_norm.png", plot = plt_ms_norm, width = 8, height = 6, units = "cm")
saveRDS(plt_ms_norm, "figs/ms_rate_norm.rds")

# =============================================================================
# Blink rate plots
# =============================================================================

# ---- Baseline-corrected rate ----
plt_bk_norm <- plot_smoothed_rate_from_binary(
  df, span = 100, colors = type_colors,
  event_col = "bk_imp", xlim = c(0, 600),
  norm = TRUE, se_type = "Cousineau-Morey"
)
plt_bk_norm
ggsave("figs/bk_rate_norm.png", plot = plt_bk_norm, width = 8, height = 6, units = "cm")
saveRDS(plt_bk_norm, "figs/bk_rate_norm.rds")

message("All msbk epoch plots saved.")

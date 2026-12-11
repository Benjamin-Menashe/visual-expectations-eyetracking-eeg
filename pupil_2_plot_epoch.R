# =============================================================================
# pupil_2_plot_epoch.R - Plot pupil dilation time-course
# =============================================================================
# Input:  ET_data/SD_leye_pupilEpoch_clean.zip
# Output: figs/pupil_size_abs.png/rds, figs/pupil_size_norm.png/rds
#
# Description: Plots absolute and baseline-normalized pupil dilation over time,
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
# Pupil time-course plotting function
# =============================================================================

#' Plot smoothed pupil size by condition with ± SE ribbons.
#'
#' @param data            Epoch data frame with pupil size time-series.
#' @param span            Gaussian kernel width in samples.
#' @param colors          Named colour vector.
#' @param size_col        Name of the pupil size column (e.g. "size_imp").
#' @param xlim            Optional x-axis limits (ms).
#' @param norm_percent    If TRUE, express as % change from baseline.
#' @param baseline_window Time window (ms) for baseline computation.
#' @param se_type         "trial", "subject", or "Cousineau-Morey".
plot_pupil_by_condition <- function(data, span, colors,
                                    time_col  = "time_ms",
                                    size_col,
                                    subj_col  = "PID",
                                    cond_col  = "type",
                                    trial_col = "trial_ID",
                                    xlim = NULL,
                                    norm_percent    = FALSE,
                                    baseline_window = c(-100, 0),
                                    se_type = c("trial", "subject",
                                                 "Cousineau-Morey")) {
  se_type <- match.arg(se_type)

  # 1) Trial-level smoothing
  trial_df <- data %>%
    arrange(.data[[subj_col]], .data[[cond_col]],
            .data[[trial_col]], .data[[time_col]]) %>%
    group_by(.data[[subj_col]], .data[[cond_col]], .data[[trial_col]]) %>%
    mutate(size_smooth = smooth_na_gaussian(.data[[size_col]], span)) %>%
    ungroup()

  # 2) Trial-level baseline normalisation
  if (norm_percent && se_type == "trial") {
    trial_df <- trial_df %>%
      group_by(.data[[subj_col]], .data[[cond_col]], .data[[trial_col]]) %>%
      mutate(
        baseline    = mean(size_smooth[.data[[time_col]] >= baseline_window[1] &
                                         .data[[time_col]] <  baseline_window[2]],
                           na.rm = TRUE),
        size_smooth = 100 * (size_smooth - baseline) / baseline
      ) %>%
      ungroup()
  }

  # 3) Subject × condition × time
  subj_df <- trial_df %>%
    group_by(.data[[subj_col]], .data[[cond_col]], .data[[time_col]]) %>%
    summarise(size = mean(size_smooth, na.rm = TRUE), .groups = "drop") %>%
    arrange(.data[[subj_col]], .data[[cond_col]], .data[[time_col]]) %>%
    group_by(.data[[subj_col]], .data[[cond_col]]) %>%
    mutate(size_smooth = smooth_na_gaussian(size, span)) %>%
    ungroup()

  # 4) Subject-level baseline normalisation
  if (norm_percent && se_type != "trial") {
    subj_df <- subj_df %>%
      group_by(.data[[subj_col]], .data[[cond_col]]) %>%
      mutate(
        baseline    = mean(size_smooth[.data[[time_col]] >= baseline_window[1] &
                                         .data[[time_col]] <  baseline_window[2]],
                           na.rm = TRUE),
        size_smooth = 100 * (size_smooth - baseline) / baseline
      ) %>%
      ungroup()
  }

  # 5) Grand means
  mean_df <- subj_df %>%
    group_by(.data[[cond_col]], .data[[time_col]]) %>%
    summarise(mean_size = mean(size_smooth, na.rm = TRUE),
              .groups = "drop")

  # 6) SE computation
  if (se_type == "trial") {
    se_df <- trial_df %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        se_size = sd(size_smooth, na.rm = TRUE) /
                  sqrt(sum(!is.na(size_smooth))),
        .groups = "drop"
      )

  } else if (se_type == "subject") {
    se_df <- subj_df %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        se_size = sd(size_smooth, na.rm = TRUE) /
                  sqrt(sum(!is.na(size_smooth))),
        .groups = "drop"
      )

  } else {
    # Cousineau–Morey
    n_cond     <- n_distinct(subj_df[[cond_col]])
    correction <- sqrt(n_cond / (n_cond - 1))

    se_df <- subj_df %>%
      group_by(.data[[subj_col]], .data[[time_col]]) %>%
      mutate(subj_mean = mean(size_smooth, na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(size_norm = size_smooth - subj_mean) %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      mutate(grand_mean = mean(size_norm, na.rm = TRUE)) %>%
      ungroup() %>%
      mutate(size_norm = size_norm + grand_mean) %>%
      group_by(.data[[cond_col]], .data[[time_col]]) %>%
      summarise(
        se_size = sd(size_norm, na.rm = TRUE) /
                  sqrt(sum(!is.na(size_norm))) * correction,
        .groups = "drop"
      )
  }

  # 7) Join and plot
  summary_df <- left_join(mean_df, se_df, by = c(cond_col, time_col))

  p <- ggplot(
    summary_df,
    aes(x     = .data[[time_col]],
        y     = mean_size,
        color = .data[[cond_col]],
        fill  = .data[[cond_col]])
  ) +
    geom_ribbon(aes(ymin = mean_size - se_size, ymax = mean_size + se_size),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 0.5) +
    scale_color_manual(values = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    scale_fill_manual(values  = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    labs(
      x     = "Time (ms)",
      y     = if (norm_percent) "Pupil size (%)"
              else "Pupil size (a.u.)",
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

df <- read_csv("ET_data/SD_leye_pupilEpoch_clean.zip") %>%
  mutate(type = factor(type, levels = c("switch", "no_switch", "cued_switch")))

# ---- Exclude blink-contaminated trials ----
df_trial <- read_csv("ET_data/SD_leye_pupil500to1000_clean.csv") %>%
  filter(!is.na(type))

bad_trials <- df_trial %>%
  filter(bk_during_trial == 1) %>%
  pull(trial_ID)

df <- df %>% filter(!trial_ID %in% bad_trials)

# =============================================================================
# Plot (baseline-corrected, % change)
# =============================================================================

plt_pupil <- plot_pupil_by_condition(
  data         = df,
  span         = 100,
  colors       = type_colors,
  size_col     = "size_imp",
  xlim         = c(0, 1000),
  norm_percent = TRUE,
  se_type      = "trial"
) +
  scale_y_continuous(
    breaks = c(-1, 0, 1, 2),
    labels = c("-1%", "0%", "1%", "2%")
  )
plt_pupil

# ---- Save ----
dir.create("figs", showWarnings = FALSE)
ggsave("figs/pupil_rate_norm.png", plot = plt_pupil,
       width = 8, height = 6, units = "cm", bg = "white")
saveRDS(plt_pupil, "figs/pupil_rate_norm.rds")
message("Saved: figs/pupil_rate_norm")

# =============================================================================
# eeg_2_plot_epoch.R - Plot grand-average ERP waveforms
# =============================================================================
# Input:  EEG_data/SD_EEG_Epoch_clean.zip
# Output: figs/ERP_C3C4.png, figs/ERP_C3C4.rds
#
# Description: Plots grand-average ERP waveforms for the C3/C4 electrode pair,
# applying Cousineau-Morey within-subject standard error ribbons.
# =============================================================================


rm(list = ls())
library(dplyr)
library(ggplot2)
library(readr)
library(ggpubr)
library(mmand)

# setwd("path/to/repo") # Run from repository root

# =============================================================================
# Colour palette (underscore keys matching data factor levels)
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
# Diagnostic helpers (adapted from EEG_helpers.R)
# =============================================================================

#' Per-subject data quality summary for EEG epochs.
#'
#' Computes percent valid data, baseline RMS, and peak-to-peak range.
#' Flags subjects whose baseline RMS is > 2.5 SD above the group mean or
#' who have < 50% valid data.
run_health_check <- function(df, value_col = "C3C4",
                             baseline_window = c(-100, 0)) {
  df %>%
    rename(val = !!sym(value_col)) %>%
    group_by(PID) %>%
    summarise(
      percent_valid_data = sum(!is.na(val)) / n() * 100,
      baseline_rms = sqrt(mean(
        val[time_ms >= baseline_window[1] & time_ms <= baseline_window[2]]^2,
        na.rm = TRUE
      )),
      max_peak_to_peak = max(val, na.rm = TRUE) - min(val, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      suggest_reject = percent_valid_data < 50 |
        baseline_rms > (mean(baseline_rms) + 2.5 * sd(baseline_rms))
    ) %>%
    arrange(desc(suggest_reject))
}

#' Faceted per-subject ERP plots for visual inspection.
inspect_subjects <- function(df, value_col = "C3C4", smooth_ms = 20) {
  srate         <- 500
  sigma_samples <- (smooth_ms / 2) / (1000 / srate)

  subj_data <- df %>%
    rename(val = !!sym(value_col)) %>%
    group_by(PID, type, time_ms) %>%
    summarise(
      m          = mean(val, na.rm = TRUE),
      prop_valid = sum(!is.na(val)) / n(),
      .groups    = "drop"
    )

  if (smooth_ms > 0) {
    subj_data <- subj_data %>%
      group_by(PID, type) %>%
      mutate(m = mmand::gaussianSmooth(m, sigma_samples)) %>%
      ungroup()
  }

  ggplot(subj_data, aes(x = time_ms, y = m, color = type)) +
    geom_line(alpha = 0.8) +
    facet_wrap(~PID, scales = "free_y") +
    geom_vline(xintercept = 0, linetype = "dotted") +
    scale_color_manual(values = type_colors, labels = type_labels) +
    theme_minimal(base_size = 9) +
    labs(
      title    = paste("Individual Subject ERPs:", value_col),
      subtitle = "Use this to identify subjects with high noise or flat signals",
      y = expression(paste("Amplitude (", mu, "V)")),
      x = "Time (ms)"
    ) +
    theme(legend.position = "bottom")
}

# =============================================================================
# ERP plotting function
# =============================================================================

#' Plot grand-average ERP with baseline correction, outlier rejection,
#' Gaussian smoothing, and within-subject SE ribbons.
#'
#' @param df              Epoch data frame with PID, trial_ID, type, time_ms,
#'                        and the value column.
#' @param value_col       Name of the ERP amplitude column (default "C3C4").
#' @param baseline_window Time window (ms) for per-trial baseline correction.
#' @param use_in2SD       SD threshold for iterative outlier rejection (0 = off).
#' @param se_type         "trial", "subject", or "CM" (Cousineau–Morey).
#' @param smooth_ms       Gaussian smoothing width in ms (0 = no smoothing).
#' @param colors          Named colour vector for condition factor levels.
plot_erp_advanced <- function(df,
                              value_col       = "C3C4",
                              baseline_window = c(-100, 0),
                              use_in2SD       = 0,
                              se_type         = "trial",
                              smooth_ms       = 20,
                              colors          = type_colors) {

  # 1. Setup
  df    <- df %>% rename(val = !!sym(value_col))
  srate <- 500
  ms_per_sample  <- 1000 / srate
  sigma_samples  <- (smooth_ms / 2) / ms_per_sample

  # 2. Baseline correction (per-trial)
  df <- df %>%
    group_by(trial_ID) %>%
    mutate(val = val - mean(
      val[time_ms >= baseline_window[1] & time_ms <= baseline_window[2]],
      na.rm = TRUE
    )) %>%
    ungroup()

  # 3. Iterative outlier rejection helper
  apply_in2SD <- function(v, sdk) {
    v <- v[!is.na(v)]
    if (length(v) < 2 || sdk == 0) {
      return(list(m = mean(v), se = sd(v) / sqrt(length(v))))
    }
    m1 <- mean(v); sd1 <- sd(v)
    v1 <- v[v >= (m1 - sdk * sd1) & v <= (m1 + sdk * sd1)]
    if (length(v1) < 2) return(list(m = mean(v1), se = 0))
    m2 <- mean(v1); sd2 <- sd(v1)
    v2 <- v1[v1 >= (m2 - sdk * sd2) & v1 <= (m2 + sdk * sd2)]
    list(m = mean(v2), se = sd(v2) / sqrt(max(length(v2) - 1, 1)))
  }

  # 4. Aggregation
  if (se_type == "trial") {
    res <- df %>%
      group_by(type, time_ms) %>%
      summarise(
        stats = list(apply_in2SD(val, use_in2SD)),
        .groups = "drop"
      ) %>%
      mutate(
        mean_val = purrr::map_dbl(stats, "m"),
        se_val   = purrr::map_dbl(stats, "se")
      )

  } else if (se_type %in% c("subject", "CM")) {
    subj_means <- df %>%
      group_by(PID, type, time_ms) %>%
      summarise(m = apply_in2SD(val, use_in2SD)$m, .groups = "drop")

    if (se_type == "CM") {
      n_cond            <- length(unique(subj_means$type))
      correction_factor <- sqrt(n_cond / (n_cond - 1))
      subj_means <- subj_means %>%
        group_by(PID, time_ms) %>%
        mutate(subj_avg = mean(m)) %>%
        group_by(time_ms) %>%
        mutate(grand_avg = mean(m),
               m = (m - subj_avg + grand_avg)) %>%
        ungroup()
    }

    res <- subj_means %>%
      group_by(type, time_ms) %>%
      summarise(
        mean_val = mean(m),
        se_val   = sd(m) / sqrt(n()),
        .groups  = "drop"
      )
    if (se_type == "CM") res$se_val <- res$se_val * correction_factor
  }

  # 5. Gaussian smoothing
  if (smooth_ms > 0) {
    res <- res %>%
      group_by(type) %>%
      mutate(
        mean_val = mmand::gaussianSmooth(mean_val, sigma_samples),
        se_val   = mmand::gaussianSmooth(se_val,   sigma_samples)
      ) %>%
      ungroup()
  }

  # 6. Plot
  ggplot(res, aes(x = time_ms, y = mean_val, color = type, fill = type)) +
    geom_ribbon(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 0.5) +
    scale_color_manual(values = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    scale_fill_manual(values  = colors, labels = type_labels, breaks = c("switch", "cued_switch", "no_switch")) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = 0) +
    labs(
      y     = expression(paste("Amplitude (", mu, "V)")),
      x     = "Time (ms)",
      color = NULL, fill = NULL
    ) +
    theme_minimal()
}

# =============================================================================
# Load data
# =============================================================================

longEEG <- read_csv("EEG_data/SD_EEG_Epoch_clean.zip") %>%
  mutate(type = factor(type, levels = c("switch", "no_switch", "cued_switch")))

# ---- Optional: run diagnostics (uncomment to inspect) ----
# health <- run_health_check(longEEG)
# print(health)
# inspect_subjects(longEEG)

# ---- Exclude bad subjects (identified via visual inspection) ----
bad_subjects <- c("07_Y", "15_M", "19_L", "21_R", "24_A", "31_A")
df <- longEEG %>%
  filter(!PID %in% bad_subjects)

# =============================================================================
# Plot ERP (Cousineau–Morey SE)
# =============================================================================

plt <- plot_erp_advanced(
  df,
  value_col = "C3C4",
  use_in2SD = 0,
  se_type   = "CM",
  smooth_ms = 10,
  colors    = type_colors
)

plt <- plt +
  theme_pubr(base_size = 8) +
  coord_cartesian(xlim = c(0, 800)) +
  theme(
    axis.text.x = element_text(size = 8),
    axis.title  = element_text(size = 8),
    legend.title   = element_blank(),
    plot.title     = element_blank(),
    plot.subtitle  = element_blank()
  )
plt

# ---- Save C3C4 ----
dir.create("figs", showWarnings = FALSE)
ggsave("figs/ERP_C3C4.png", plot = plt,
       width = 8, height = 6, units = "cm", bg = "white")
saveRDS(plt, "figs/ERP_C3C4.rds")
message("Saved: figs/ERP_C3C4")


# =============================================================================
# eeg_5_msbk_model.R - Cross-modal P300 ~ microsaccade RT analysis
# =============================================================================
# Input:  EEG_data/SD_EEG_C3C4_clean.csv
#         ET_data/SD_leye_msbk200to600_clean.csv
# Output: stats/P300_msRT*.txt, figs/P300_msRT_scatter.png/rds
#
# Description: Tests the relationship between trial-level P300 and microsaccade
# RT (msRT), controlling for condition, focusing on switch and cued_switch conditions.
# Includes random slopes for the continuous predictor.
# =============================================================================


rm(list = ls())

# setwd("path/to/repo") # Run from repository root
source("utils_analysis.R")
source("utils_plotting.R")

# =============================================================================
# Load and merge EEG + microsaccade data
# =============================================================================

message("Loading EEG trial data...")
eeg_df <- read_csv("EEG_data/SD_EEG_C3C4_clean.csv", show_col_types = FALSE) %>%
  mutate(type = recode(type, "switch" = "uncued_switch")) %>%
  mutate(type = factor(type, levels = c("no_switch", "uncued_switch", "cued_switch")))

message("Loading microsaccade data...")
msbk_df <- read_csv("ET_data/SD_leye_msbk200to600_clean.csv", show_col_types = FALSE)

# Merge by trial_ID — keep only trials with both P300 and msRT,
# and exclude trials where a blink preceded the microsaccade.
merged <- eeg_df %>%
  select(trial_ID, PID, type, sn_n, p300_amp) %>%
  inner_join(
    msbk_df %>% select(trial_ID, msRT),
    by = "trial_ID"
  ) %>%
  filter(!is.na(p300_amp) & !is.na(msRT)) %>%
  mutate(type = droplevels(type))

# ---- Exclude bad EEG subjects ----
bad_subjects <- c("07_Y", "15_M", "19_L", "21_R", "24_A", "31_A")
merged <- merged %>%
  filter(!PID %in% bad_subjects)

message("Merged dataset: ", n_distinct(merged$PID), " participants, ",
        nrow(merged), " trials with both P300 and msRT.")


# =============================================================================
# Outlier removal
# =============================================================================

df <- merged %>%
  remove_outliers_by_id(PID, p300_amp, k = 2) %>%
  remove_outliers_by_id(PID, msRT) %>%
  mutate(
    msRT_z = as.numeric(scale(msRT)),
    p300_amp_z = as.numeric(scale(p300_amp))
  )

message("After outlier removal: ", nrow(df), " trials.")


# =============================================================================
# LME Models
# =============================================================================

# 1. P300 amp ~ msRT
message("\nFitting Model: P300 amp ~ msRT ...")
contrasts(df$type) <- contr.sum(nlevels(df$type))
mdl_amp <- lmer(p300_amp_z ~ msRT_z * type + sn_n + (1 | PID),
                data = df, REML = TRUE)

message("\n--- Model Estimates (Fixed Effects) ---")
print(summary(mdl_amp, ddf = "Satterthwaite")$coefficients)

if (requireNamespace("emmeans", quietly = TRUE)) {
  message("\n--- Estimated Marginal Trends (msRT by Condition) ---")
  emt <- emmeans::emtrends(mdl_amp, specs = "type", var = "msRT_z", lmer.df = "satterthwaite")
  print(emmeans::test(emt))
}

if (requireNamespace("MuMIn", quietly = TRUE)) {
  message("\n--- R-squared ---")
  print(MuMIn::r.squaredGLMM(mdl_amp))
}

if (requireNamespace("effectsize", quietly = TRUE)) {
  message("\n--- Standardized Parameters ---")
  print(effectsize::standardize_parameters(mdl_amp))
}

# Save a customized summary instead of the default pairwise comparisons
dir.create("stats", showWarnings = FALSE, recursive = TRUE)
sink("stats/P300_amp_by_msRT.txt")
cat("Model Results: P300_amp_by_msRT\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat(strrep("=", 60), "\n\n")
cat("MODEL SUMMARY\n")
cat(strrep("-", 40), "\n")
print(summary(mdl_amp, ddf = "Satterthwaite"))

if (requireNamespace("emmeans", quietly = TRUE)) {
  cat("\n\nESTIMATED MARGINAL TRENDS (msRT by Condition)\n")
  cat(strrep("-", 40), "\n")
  emt <- emmeans::emtrends(mdl_amp, specs = "type", var = "msRT_z", lmer.df = "satterthwaite")
  print(emmeans::test(emt))
}

if (requireNamespace("MuMIn", quietly = TRUE)) {
  cat("\n\nR-SQUARED ESTIMATES\n")
  cat(strrep("-", 40), "\n")
  print(MuMIn::r.squaredGLMM(mdl_amp))
}
if (requireNamespace("effectsize", quietly = TRUE)) {
  cat("\n\nSTANDARDIZED PARAMETERS\n")
  cat(strrep("-", 40), "\n")
  print(effectsize::standardize_parameters(mdl_amp))
}
sink()
message("Model results saved to: stats/P300_amp_by_msRT.txt")




# =============================================================================
# Scatter plots
# =============================================================================
# Generate a simple function to plot
plot_scatter <- function(data, x_var, y_var, x_label, y_label, filename) {
  plt <- ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]], color = type)) +
    geom_point(alpha = 0.6, size = 2, shape = 16) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, alpha = 0.2) +
    scale_color_manual(values = type_colors, labels = type_labels) +
    labs(x = x_label, y = y_label, color = NULL) +
    theme_pubr(base_size = 8) +
    theme(
      axis.text    = element_text(size = 8),
      axis.title   = element_text(size = 8),
      legend.position = "right"
    )
  save_figure(plt, filename, width = 12, height = 10)
}

plot_scatter(df, "msRT", "p300_amp", "Microsaccade RT (ms)", expression(paste("P300 amplitude (", mu, "V)")), "P300_amp_msRT_scatter")

message("\nP300 ~ msRT analysis complete.")


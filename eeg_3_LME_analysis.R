# =============================================================================
# eeg_3_LME_analysis.R - LME analysis of ERP component amplitudes & latencies
# =============================================================================
# Input:  EEG_data/SD_EEG_C3C4_clean.csv
# Output: stats/ ... .txt
#         figs/ ... .png
#
# Description: For each ERP component on C3/C4 (N1, P2, N2, P300):
#   1. Outlier removal (per-participant SD-based trimming, k=2)
#   2. Test for differences in trial counts across conditions
#   3. Fit LME: amplitude ~ type + sn_n + (1 | PID)
#   4. Save model results
#   5. Make plots (bar + identity)
#   6. Save plots
# =============================================================================


rm(list = ls())

# setwd("path/to/repo") # Run from repository root
source("utils_analysis.R")
source("utils_plotting.R")

# =============================================================================
# Load data
# =============================================================================

message("Loading trial-level EEG data...")
eeg_trials <- read_csv("EEG_data/SD_EEG_C3C4_clean.csv", show_col_types = FALSE) %>%
  mutate(type = recode(type, "switch" = "uncued_switch")) %>%
  mutate(type = factor(type, levels = c("no_switch", "uncued_switch", "cued_switch")))

# ---- Exclude bad subjects (identified via visual inspection) ----
bad_subjects <- c("07_Y", "15_M", "19_L", "21_R", "24_A", "31_A")
eeg_trials <- eeg_trials %>%
  filter(!PID %in% bad_subjects)

message(
  "Excluded ", length(bad_subjects), " bad subjects: ",
  paste(bad_subjects, collapse = ", ")
)
message(
  "Loaded EEG data: ", n_distinct(eeg_trials$PID), " participants, ",
  nrow(eeg_trials), " trials."
)


# =============================================================================
# Helper: auto-compute y-positions for significance brackets
# =============================================================================

auto_sig_y <- function(emm_df, sig_df) {
  n_sig <- sum(!is.na(sig_df$label))
  if (n_sig == 0) {
    return(NULL)
  }

  upper <- max(emm_df$emmean + emm_df$SE)
  lower <- min(emm_df$emmean - emm_df$SE)
  rng <- upper - lower

  if (mean(emm_df$emmean) >= 0) {
    upper + rng * seq(0.15, by = 0.10, length.out = n_sig)
  } else {
    lower - rng * seq(0.15, by = 0.10, length.out = n_sig)
  }
}


# #############################################################################
# P300 — amplitude (individualized peak)
# #############################################################################

df <- eeg_trials %>%
  filter(!is.na(p300_amp))

n_before_2sd <- nrow(df)
df <- df %>% remove_outliers_by_id(PID, p300_amp, k = 2)
n_after_2sd <- nrow(df)
pct_removed <- 100 * (n_before_2sd - n_after_2sd) / n_before_2sd
message(sprintf("P300 Peak Amplitude: Removed %.2f%% of trials via 2SD filter", pct_removed))
subj_means <- df %>% compute_subj_means(PID, p300_amp)

outliers <- outlier_list(subj_means, k = 2)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(p300_amp ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "P300_amplitude")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

plt_1 <- plot_bar(emm_df, type_colors,
  y_label = expression(paste("P300 amplitude (", mu, "V)"))
)
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = 11.9)

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch",
  y_type = "uncued_switch",
  x_label = expression(paste("Cued switch P300 (", mu, "V)")),
  y_label = expression(paste("Uncued switch P300 (", mu, "V)")),
  add_centroid = TRUE
)

save_figure(plt_1, "p300_amp_bar", width = 10, height = 12)
save_figure(plt_2, "p300_amp_identity", width = 12, height = 12)

# ---- P300 latency ----
lat_df <- eeg_trials %>%
  filter(!is.na(p300_lat)) %>%
  distinct(PID, type, p300_lat)

mdl_lat <- lmer(p300_lat ~ type + (1 | PID), data = lat_df, REML = TRUE)
summary(mdl_lat)
save_model_results(mdl_lat, "P300_latency")

emm_lat <- as.data.frame(emmeans(mdl_lat, ~type))
sig_lat <- make_sig_df(mdl_lat)
print_sig_df(sig_lat)

plt_lat <- plot_bar(emm_lat, type_colors, y_label = "P300 peak latency (ms)", lim = c(250, 480))
plt_lat <- add_sig_lines(plt_lat, sig_lat, y_position = c(460, 440))
save_figure(plt_lat, "p300_lat_bar", width = 10, height = 12)

# #############################################################################
# P300 — amplitude (fixed window)
# #############################################################################

df <- eeg_trials %>%
  filter(!is.na(p300_fix_amp))

n_before_2sd <- nrow(df)
df <- df %>% remove_outliers_by_id(PID, p300_fix_amp, k = 2)
n_after_2sd <- nrow(df)
pct_removed <- 100 * (n_before_2sd - n_after_2sd) / n_before_2sd
message(sprintf("P300 Fixed Amplitude: Removed %.2f%% of trials via 2SD filter", pct_removed))
subj_means <- df %>% compute_subj_means(PID, p300_fix_amp)

outliers <- outlier_list(subj_means, k = 3)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(p300_fix_amp ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "P300_fixed_amplitude")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

plt_1 <- plot_bar(emm_df, type_colors,
  y_label = expression(paste("P300 fixed amplitude (", mu, "V)"))
)
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = auto_sig_y(emm_df, sig_df))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch",
  y_type = "uncued_switch",
  x_label = expression(paste("Cued switch P300 (", mu, "V)")),
  y_label = expression(paste("Uncued switch P300 (", mu, "V)")),
  add_centroid = TRUE
)

save_figure(plt_1, "p300_fix_amp_bar", width = 10, height = 12)
save_figure(plt_2, "p300_fix_amp_identity", width = 12, height = 12)

message("All EEG component analyses complete.")

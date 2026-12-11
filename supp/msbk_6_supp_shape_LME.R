# =============================================================================
# msbk_6_supp_shape_LME.R - Supplementary shape msRT LME analysis
# =============================================================================
# Input:  ET_data/SD_leye_msbk200to600_clean.csv
# Output: stats/ms_stars.txt, stats/ms_squares.txt
#
# Description: Fits a msRT model only for SD_format = stars, and then another 
# one only for SD_format = squares to show that SD_format is not a confound.
# Saves model and plots as usual.
# =============================================================================

rm(list = ls())

# setwd("path/to/repo") # Run from repository root
source("utils_analysis.R")
source("utils_plotting.R")

# =============================================================================
# Load data
# =============================================================================

df_raw <- read_csv("ET_data/SD_leye_msbk200to600_clean.csv")
df_raw$gx <- as.factor(df_raw$gx)

df_raw <- df_raw %>%
  filter(gx != 4) %>%
  mutate(type = factor(type, levels = c("switch", "cued_switch", "no_switch")))

# #############################################################################
# 1. msRT — SD_format = stars
# #############################################################################

df <- df_raw %>%
  filter(SD_format == "stars") %>%
  remove_outliers_by_id(PID, msRT)
subj_means <- df %>% compute_subj_means(PID, msRT)

outliers <- outlier_list(subj_means, k = 3)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(msRT ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "ms_stars")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Microsaccade RT (ms) - Stars", lim = c(380, 480))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(475, 465))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "switch",
  x_label = "Cued switch msRT (ms)",
  y_label = "Uncued switch msRT (ms)",
  lim = c(200, 600)
)

save_figure(plt_1, "ms_stars_bar", width = 10, height = 12)
save_figure(plt_2, "ms_stars_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/ms_stars_bar.rds")
saveRDS(plt_2, "figs/ms_stars_identity.rds")

# #############################################################################
# 2. msRT — SD_format = squares
# #############################################################################

df <- df_raw %>%
  filter(SD_format == "squares") %>%
  remove_outliers_by_id(PID, msRT)
subj_means <- df %>% compute_subj_means(PID, msRT)

outliers <- outlier_list(subj_means, k = 3)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(msRT ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "ms_squares")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Microsaccade RT (ms) - Squares", lim = c(380, 480))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(475, 465))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "switch",
  x_label = "Cued switch msRT (ms)",
  y_label = "Uncued switch msRT (ms)",
  lim = c(200, 600)
)

save_figure(plt_1, "ms_squares_bar", width = 10, height = 12)
save_figure(plt_2, "ms_squares_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/ms_squares_bar.rds")
saveRDS(plt_2, "figs/ms_squares_identity.rds")

message("msbk_6_supp_shape_LME analysis complete.")

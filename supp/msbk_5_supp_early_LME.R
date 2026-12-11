# =============================================================================
# msbk_5_supp_early_LME.R - Supplementary early msRT LME analysis
# =============================================================================
# Input:  ET_data/SD_leye_msbk200to600_clean.csv
# Output: stats/ms_supp_early.txt
#
# Description: Fits a model like the main LME on msRT, but using only the 
# early window 200-450ms. Saves model and plots as usual.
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
# 1. msRT — early window (200–450 ms)
# #############################################################################

df <- df_raw %>%
  filter(msRT >= 200 & msRT <= 450) %>%
  remove_outliers_by_id(PID, msRT)
subj_means <- df %>% compute_subj_means(PID, msRT)

outliers <- outlier_list(subj_means, k = 1)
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
save_model_results(mdl, "ms_supp_early")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Early Microsaccade RT (ms)", lim = c(250, 350))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(345, 335))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "switch",
  x_label = "Cued switch early msRT (ms)",
  y_label = "Uncued switch early msRT (ms)",
  lim = c(200, 450)
)

save_figure(plt_1, "ms_supp_early_bar", width = 10, height = 12)
save_figure(plt_2, "ms_supp_early_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/ms_supp_early_bar.rds")
saveRDS(plt_2, "figs/ms_supp_early_identity.rds")

message("msbk_5_supp_early_LME analysis complete.")

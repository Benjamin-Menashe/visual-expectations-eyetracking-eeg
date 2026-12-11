# =============================================================================
# msbk_3_LME_analysis.R - LME analysis of microsaccade & blink RT
# =============================================================================
# Input:  ET_data/SD_leye_msbk200to600_clean.csv
# Output: stats/msbkRT.txt, stats/msRT.txt, stats/bkRT.txt, stats/ms_early.txt
#
# Description: Runs four LME models evaluating reaction time to the first
# microsaccade, blink, or whichever comes first, adjusting for subject as a
# random effect. Produces statistical summaries and corresponding plots.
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
  mutate(type = recode(type, "switch" = "uncued_switch")) %>%
  mutate(type = factor(type, levels = c("no_switch", "uncued_switch", "cued_switch")))

str(df_raw)

# #############################################################################
# 1. msbkRT — combined microsaccade / blink RT (full 200–600 ms window)
# #############################################################################

df <- df_raw %>% remove_outliers_by_id(PID, msbkRT)
subj_means <- df %>% compute_subj_means(PID, msbkRT)

outliers <- outlier_list(subj_means, k = 3)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(msbkRT ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "msbkRT")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar plot ----

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "OMI latency (ms)", lim = c(360, 480))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(470, 460))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "uncued_switch",
  x_label = "Cued switch OMI (ms)",
  y_label = "Uncued switch OMI (ms)",
  lim = c(200, 600),
  add_centroid = FALSE
)

save_figure(plt_1, "msbkRT_bar", width = 10, height = 12)
save_figure(plt_2, "msbkRT_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/msbkRT_bar.rds")
saveRDS(plt_2, "figs/msbkRT_identity.rds")


# #############################################################################
# 2. msRT — microsaccade RT only (full 200–600 ms window)
# #############################################################################

df <- df_raw %>% remove_outliers_by_id(PID, msRT)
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
save_model_results(mdl, "msRT")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar plot ----

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Microsaccade RT (ms)", lim = c(380, 480))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(475, 465))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "uncued_switch",
  x_label = "Cued switch msRT (ms)",
  y_label = "Uncued switch msRT (ms)",
  lim = c(200, 600),
  add_centroid = FALSE
)

save_figure(plt_1, "msRT_bar", width = 10, height = 12)
save_figure(plt_2, "msRT_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/msRT_bar.rds")
saveRDS(plt_2, "figs/msRT_identity.rds")


# #############################################################################
# 3. bkRT — blink RT only (full 200–600 ms window)
# #############################################################################

df <- df_raw %>% remove_outliers_by_id(PID, bkRT)
subj_means <- df %>% compute_subj_means(PID, bkRT)

outliers <- outlier_list(subj_means, k = 1)
df <- df %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>%
  group_by(type) %>%
  summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(bkRT ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "bkRT")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar plot ----

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Blink RT (ms)", lim = c(360, 480))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(470))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "uncued_switch",
  x_label = "Cued switch blink RT (ms)",
  y_label = "Uncued switch blink RT (ms)",
  lim = c(200, 600),
  add_centroid = FALSE
)

save_figure(plt_1, "bkRT_bar", width = 10, height = 12)
save_figure(plt_2, "bkRT_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/bkRT_bar.rds")
saveRDS(plt_2, "figs/bkRT_identity.rds")

# #############################################################################
# 4. ms_early — microsaccade RT only (early 200–450 ms window)
# #############################################################################

df <- df_raw %>%
  filter(msRT >= 200 & msRT <= 450) %>%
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
save_model_results(mdl, "ms_early")

emm_df <- as.data.frame(emmeans(mdl, ~type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors, y_label = "Early Microsaccade RT (ms)", lim = c(250, 350))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(340))

plt_2 <- plot_identity(subj_means,
  x_type = "cued_switch", y_type = "uncued_switch",
  x_label = "Cued switch early msRT (ms)",
  y_label = "Uncued switch early msRT (ms)",
  lim = c(200, 450),
  add_centroid = FALSE
)

save_figure(plt_1, "ms_early_bar", width = 10, height = 12)
save_figure(plt_2, "ms_early_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/ms_early_bar.rds")
saveRDS(plt_2, "figs/ms_early_identity.rds")


message("All msbk analyses complete.")

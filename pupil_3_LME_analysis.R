# =============================================================================
# pupil_3_LME_analysis.R - LME analysis of pupil dilation
# =============================================================================
# Input:  ET_data/SD_leye_pupil500to1000_clean.csv
# Output: stats/pupil_pct.txt, stats/pupil_maxp.txt, stats/pupil_lat.txt
#         figs/pupil_pct_bar.png/rds, figs/pupil_pct_identity.png/rds
#         figs/pupil_maxp_bar.png/rds, figs/pupil_maxp_identity.png/rds
#         figs/pupil_lat_bar.png/rds, figs/pupil_lat_identity.png/rds
#
# Description: Runs three LME models on trial-level pupil dilation, adjusting
# for subject as a random effect. Produces statistical summaries and plots.
#   pupil_pct  - mean % change, 750-1000 ms window
#   pupil_maxp - peak % change, 400-1000 ms (after 50 ms Gaussian smoothing)
#   pupil_lat  - latency of peak dilation in ms, 400-1000 ms
# =============================================================================


rm(list = ls())

# setwd("path/to/repo") # Run from repository root
source("utils_analysis.R")
source("utils_plotting.R")

type_colors <- c(
  uncued_switch = "#E74C3C",
  cued_switch = "#F4D03F",
  no_switch   = "#69b3a2"
)

# =============================================================================
# Load data
# =============================================================================

df_raw <- read_csv("ET_data/SD_leye_pupil500to1000_clean.csv",
                   show_col_types = FALSE) %>%
  filter(!is.na(type)) %>%
  mutate(type = recode(type, "switch" = "uncued_switch")) %>%
  mutate(type = factor(type, levels = c("no_switch", "uncued_switch", "cued_switch")))

str(df_raw)


# #############################################################################
# 1. pupil_pct — mean % change from baseline, 750-1000 ms window
# #############################################################################

df         <- df_raw %>%
  filter(is.finite(pupil_pct)) %>%
  remove_outliers_by_id(PID, pupil_pct)
subj_means <- df %>% compute_subj_means(PID, pupil_pct)

outliers   <- outlier_list(subj_means, k = 3)
df         <- df         %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>% group_by(type) %>% summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(pupil_pct ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "pupil_pct")

emm_df <- as.data.frame(emmeans(mdl, ~ type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors,
                  y_label = "Mean late pupil dilation %", lim = c(-1, 3.5)) +
  geom_hline(yintercept = 0) + 
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%"))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(3.40, 3))

plt_2 <- plot_identity(subj_means,
                       x_type  = "cued_switch",
                       y_type  = "uncued_switch",
                       x_label = "Cued switch pupil, 750-1000 ms (%)",
                       y_label = "Uncued switch pupil, 750-1000 ms (%)",
                       lim = c(-7, 15),
                       add_centroid = FALSE) +
  scale_y_continuous(breaks = c(-5, 0, 5, 10, 15),
                     labels = c("-5%", "0%", "5%", "10%", "15%")) +
  scale_x_continuous(breaks = c(-5, 0, 5, 10, 15),
                     labels = c("-5%", "0%", "5%", "10%", "15%"))

save_figure(plt_1, "pupil_pct_bar",      width = 10, height = 12)
save_figure(plt_2, "pupil_pct_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/pupil_pct_bar.rds")
saveRDS(plt_2, "figs/pupil_pct_identity.rds")


# #############################################################################
# 2. pupil_maxp — peak % change from baseline, 400-1000 ms (50 ms smoothing)
# #############################################################################

df         <- df_raw %>%
  filter(is.finite(pupil_maxp)) %>%
  remove_outliers_by_id(PID, pupil_maxp)
subj_means <- df %>% compute_subj_means(PID, pupil_maxp)

outliers   <- outlier_list(subj_means, k = 3)
df         <- df         %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>% group_by(type) %>% summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(pupil_maxp ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "pupil_maxp")

emm_df <- as.data.frame(emmeans(mdl, ~ type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors,
                  y_label = "Peak pupil %", lim = c(2,7)) +
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%"))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(6.75))

plt_2 <- plot_identity(subj_means,
                       x_type  = "cued_switch",
                       y_type  = "uncued_switch",
                       x_label = "Cued switch peak pupil (%)",
                       y_label = "Uncued switch peak pupil (%)",
                       lim = c(-5, 20),
                       add_centroid = FALSE) +
  scale_y_continuous(breaks = c(-5, 0, 5, 10, 15, 20),
                     labels = c("-5%", "0%", "5%", "10%", "15%", "20%")) +
  scale_x_continuous(breaks = c(-5, 0, 5, 10, 15, 20),
                     labels = c("-5%", "0%", "5%", "10%", "15%", "20%"))

save_figure(plt_1, "pupil_maxp_bar",      width = 10, height = 12)
save_figure(plt_2, "pupil_maxp_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/pupil_maxp_bar.rds")
saveRDS(plt_2, "figs/pupil_maxp_identity.rds")


# #############################################################################
# 3. pupil_lat — latency of peak dilation, 400-1000 ms (ms)
# #############################################################################

df         <- df_raw %>%
  filter(is.finite(pupil_lat)) %>%
  remove_outliers_by_id(PID, pupil_lat)
subj_means <- df %>% compute_subj_means(PID, pupil_lat)

outliers   <- outlier_list(subj_means, k = 3)
df         <- df         %>% filter(!PID %in% outliers)
subj_means <- subj_means %>% filter(!PID %in% outliers)

# Check trial counts per condition
n_trials <- df %>% group_by(type) %>% summarize(n = n())
print(n_trials)
print(chisq.test(n_trials$n))

mdl <- lmer(pupil_lat ~ type + sn_n + (1 | PID), data = df, REML = TRUE)
summary(mdl)
save_model_results(mdl, "pupil_lat")

emm_df <- as.data.frame(emmeans(mdl, ~ type))
sig_df <- make_sig_df(mdl)
print_sig_df(sig_df)

# ---- Bar + identity plot ----
plt_1 <- plot_bar(emm_df, type_colors,
                  y_label = "Peak pupil latency (ms)", lim = c(620, 800))
plt_1 <- add_sig_lines(plt_1, sig_df, y_position = c(790, 775))

plt_2 <- plot_identity(subj_means,
                       x_type  = "cued_switch",
                       y_type  = "uncued_switch",
                       x_label = "Cued switch peak latency (ms)",
                       y_label = "Uncued switch peak latency (ms)",
                       lim = c(400, 1000),
                       add_centroid = FALSE)

save_figure(plt_1, "pupil_lat_bar",      width = 10, height = 12)
save_figure(plt_2, "pupil_lat_identity", width = 12, height = 12)
saveRDS(plt_1, "figs/pupil_lat_bar.rds")
saveRDS(plt_2, "figs/pupil_lat_identity.rds")


message("All pupil analyses complete.")


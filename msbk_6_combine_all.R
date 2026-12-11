# =============================================================================
# msbk_6_combine_all.R - Combine Fig 2 (msRT) and Fig S1 (blinkRT, msbkRT)
# =============================================================================
# Input:  figs/ms_rate_norm.rds, figs/msRT_bar.rds, figs/msRT_identity.rds,
#         figs/bkRT_bar.rds, figs/bkRT_identity.rds,
#         figs/msbkRT_bar.rds, figs/msbkRT_identity.rds
# Output: figs/Figure_1_ms_combined.png
#
# Description: Combines main microsaccade plots (A-C) above blinkRT (D-E)
# and msbkRT (F-G) into a single two-row figure panel.
# =============================================================================


rm(list = ls())
library(ggplot2)
library(ggpubr)
# setwd("path/to/repo") # Run from repository root

# ---- Top row: Fig 2 (ms rate + msRT) ----
plt_epoch <- readRDS("figs/ms_rate_norm.rds") +
  labs(y = "Microsaccade rate (Hz)")
plt_bar_ms <- readRDS("figs/msRT_bar.rds") +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))
plt_id_ms <- readRDS("figs/msRT_identity.rds") +
  labs(
    x = "Cued switch RT (ms)",
    y = "Uncued switch RT (ms)"
  ) +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))

plt_top <- ggarrange(plt_epoch, plt_bar_ms, plt_id_ms,
                     ncol = 3, widths = c(8, 5, 5),
                     labels = c("A", "B", "C"))

# ---- Bottom row: Fig S1 (blinkRT + msbkRT) ----
plt_bar_bk <- readRDS("figs/bkRT_bar.rds") +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))
plt_id_bk <- readRDS("figs/bkRT_identity.rds") +
  labs(
    x = "Cued switch RT (ms)",
    y = "Uncued switch RT (ms)"
  ) +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))

plt_bk <- ggarrange(plt_bar_bk, plt_id_bk, ncol = 2,
                    labels = c("D", "E")) +
  theme(plot.margin = margin(t = 0, r = 5, b = 0, l = 0))

plt_bar_msbk <- readRDS("figs/msbkRT_bar.rds") +
  labs(y = "Microsaccade-or-blink\nRT (ms)") +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))
plt_id_msbk <- readRDS("figs/msbkRT_identity.rds") +
  labs(
    x = "Cued switch RT (ms)",
    y = "Uncued switch RT (ms)"
  ) +
  theme(plot.margin = margin(t = 20, r = 5, b = 5, l = 5))

plt_msbk <- ggarrange(plt_bar_msbk, plt_id_msbk, ncol = 2,
                      labels = c("F", "G")) +
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 5))

plt_bottom <- ggarrange(plt_bk, plt_msbk, ncol = 2)

# ---- Combine top and bottom rows ----
plt_final <- ggarrange(plt_top, plt_bottom,
                       nrow = 2, heights = c(5.2, 4.4))

ggsave("figs/Figure_1_ms_combined.png", plot = plt_final,
       width = 18, height = 9.6, units = "cm", bg = "white")
message("Saved figs/Figure_1_ms_combined.png")


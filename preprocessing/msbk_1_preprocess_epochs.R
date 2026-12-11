# =============================================================================
# msbk_1_preprocess_epochs.R - Clean microsaccade & blink epoch data
# =============================================================================
# Input:  ET_data/SD_leye_msEpoch_raw.csv, ET_data/SD_leye_bkEpoch_raw.csv
# Output: ET_data/SD_leye_msEpoch_clean.csv, ET_data/SD_leye_bkEpoch_clean.csv,
#         ET_data/SD_leye_msbkEpoch_clean.csv (joined ms + bk)
#
# Description: Processes raw binary event time-series exported from MATLAB.
# Filters fillers, recodes conditions, imputes NAs as 0 (no event), and joins
# microsaccade and blink data into a combined dataset.
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

# =============================================
# Microsaccade epochs
# =============================================
ms_df <- read_csv("ET_data/SD_leye_msEpoch_raw.csv") %>%
  filter(type != 4) %>%
  mutate(
    type = case_when(
      type == 1 ~ "switch",
      type == 2 ~ "cued_switch",
      type == 3 ~ "no_switch"
    )
  ) %>%
  mutate(type = factor(type, levels = c("switch", "cued_switch", "no_switch")))

# Rename event column
ms_df$ms <- ms_df$event

# Truncate PID to 4 characters
ms_df$PID <- substr(ms_df$PID, 1, 4)

# Build trial ID and select columns
ms_df <- ms_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n, sep = "_")) %>%
  select(PID, sn_n, trial_ID, type, time_ms, ms)

# Impute NA → 0 (no microsaccade at this time point)
ms_df$ms_imp <- ms_df$ms
ms_df$ms_imp[is.na(ms_df$ms_imp)] <- 0

write.csv(ms_df, "ET_data/SD_leye_msEpoch_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_msEpoch_clean.csv")

# =============================================
# Blink epochs
# =============================================
bk_df <- read_csv("ET_data/SD_leye_bkEpoch_raw.csv") %>%
  filter(type != 4) %>%
  mutate(
    type = case_when(
      type == 1 ~ "switch",
      type == 2 ~ "cued_switch",
      type == 3 ~ "no_switch"
    )
  ) %>%
  mutate(type = factor(type, levels = c("switch", "cued_switch", "no_switch")))

# Rename event column
bk_df$bk <- bk_df$event

# Truncate PID
bk_df$PID <- substr(bk_df$PID, 1, 4)

# Build trial ID and select columns
bk_df <- bk_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n, sep = "_")) %>%
  select(PID, sn_n, trial_ID, type, time_ms, bk)

# Impute NA → 0 (no blink at this time point)
bk_df$bk_imp <- bk_df$bk
bk_df$bk_imp[is.na(bk_df$bk_imp)] <- 0

write.csv(bk_df, "ET_data/SD_leye_bkEpoch_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_bkEpoch_clean.csv")

# =============================================
# Join microsaccade + blink epochs
# =============================================
df <- ms_df %>%
  left_join(bk_df, by = c("PID", "sn_n", "trial_ID", "type", "time_ms"))

write.csv(df, "ET_data/SD_leye_msbkEpoch_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_msbkEpoch_clean.csv")

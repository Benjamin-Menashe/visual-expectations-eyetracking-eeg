# =============================================================================
# eeg_0_preprocess.R - Clean trial-level EEG metadata
# =============================================================================
# Input:  EEG_data/SD_EEG_C3C4_raw.csv (trial-level metadata from MATLAB)
#         SD_participant_book.csv
# Output: EEG_data/SD_EEG_C3C4_clean.csv
#
# Description: Merges raw trial metadata with participant metadata, recodes
# experimental conditions, and produces a tidy trial-level CSV.
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

# ---- Load raw EEG trial summaries ----
eeg_df <- read_csv("EEG_data/SD_EEG_C3C4_raw.csv", show_col_types = FALSE)
eeg_df$PID <- eeg_df$obs

# Hardcoded fix for mismatched PIDs
eeg_df <- eeg_df %>%
  mutate(PID = case_when(
    PID == "M_04" ~ "04_M",
    PID == "Y_06" ~ "06_Y",
    PID == "Y_07" ~ "07_Y",
    PID == "N_08" ~ "08_N",
    PID == "G_09" ~ "09_G",
    PID == "T_10" ~ "10_T",
    PID == "L_11" ~ "11_L",
    TRUE ~ PID
  ))

# ---- Merge with participant metadata ----
subj_df  <- read_csv("SD_participant_book.csv")
subj_sel <- subj_df %>%
  select(date, start_time, PID, list, SD_format, gender, yob)

eeg_df <- eeg_df %>%
  left_join(subj_sel, by = "PID")

# ---- Recode condition (gx) into readable labels ----
eeg_df <- eeg_df %>%
  mutate(
    type = factor(
      case_when(
        gx == 1 ~ "switch",
        gx == 2 ~ "cued_switch",
        gx == 3 ~ "no_switch",
        TRUE    ~ NA_character_
      ),
      levels = c("switch", "cued_switch", "no_switch")
    )
  ) %>%
  filter(!is.na(type))

# ---- Recode experiment block labels ----
eeg_df <- eeg_df %>%
  mutate(
    exp = factor(
      case_when(
        exp == "benji_exp_SD2_list1" ~ "star_1",
        exp == "benji_exp_SD2_list2" ~ "star_2",
        exp == "benji_exp_SD2_list3" ~ "star_3",
        exp == "benji_exp_SD3_list1" ~ "square_1",
        exp == "benji_exp_SD3_list2" ~ "square_2",
        exp == "benji_exp_SD3_list3" ~ "square_3",
      )
    )
  )

# ---- Rename columns for clarity ----
eeg_df <- eeg_df %>%
  rename(
    sn_n         = sn,
    trial_n_in_sn = tnum
  ) %>%
  group_by(PID) %>%
  mutate(sn_n = as.numeric(as.factor(sn_n))) %>%
  ungroup()

# ---- Compute overall trial number and unique trial ID ----
eeg_df$trial_n <- 120 * (eeg_df$sn_n - 1) + eeg_df$trial_n_in_sn
eeg_df <- eeg_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n_in_sn, sep = "_"))

# ---- Select and order columns ----
eeg_df <- eeg_df %>%
  select(
    date, start_time, time, obsi, PID, gender, yob, SD_format, list,
    trial_ID, exp, sn_n, trial_n, trial_n_in_sn, cmnt, gx, type,
    pgoodet
  )

eeg_df <- eeg_df %>%
  arrange(obsi, sn_n, trial_n_in_sn)

# ---- Save ----
write.csv(eeg_df, "EEG_data/SD_EEG_C3C4_clean.csv", row.names = FALSE)
message("Wrote: EEG_data/SD_EEG_C3C4_clean.csv")

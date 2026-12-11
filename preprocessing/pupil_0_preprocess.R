# =============================================================================
# pupil_0_preprocess.R - Clean trial-level pupil dilation summary data
# =============================================================================
# Input:  ET_data/SD_leye_pupil500to1000_raw.csv, SD_participant_book.csv
# Output: ET_data/SD_leye_pupil500to1000_clean.csv
#
# Description: Merges trial-level peak pupil measures extracted from MATLAB
# with participant metadata. Flags blink-contaminated trials to produce a
# clean summary CSV for analysis.
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

# ---- Load raw trial-level pupil data (left eye, 500–1000 ms window) ----
pupil_df     <- read_csv("ET_data/SD_leye_pupil500to1000_raw.csv")
pupil_df$PID <- pupil_df$obs

# ---- Merge with participant metadata ----
subj_df  <- read_csv("SD_participant_book.csv")
subj_sel <- subj_df %>%
  select(date, start_time, PID, list, SD_format, gender, yob)

pupil_df <- pupil_df %>%
  left_join(subj_sel, by = "PID")

# ---- Blink flags ----
# bk_during_trial: was there a blink during the 500–1000 ms window?
# bk_pre_pupil_max: did the blink occur before the pupil peak?
pupil_df$bkhit      <- ifelse(is.na(pupil_df$bkRT), 0, 1)
pupil_df$bk_pre_Pmax <- ifelse(
  !is.na(pupil_df$bkRT) & !is.na(pupil_df$PMlat) & pupil_df$bkRT < pupil_df$PMlat,
  1, 0
)

# ---- Add per-session self-report response ----
subj_sd_long <- subj_df %>%
  select(PID, SD_1, SD_2, SD_3) %>%
  pivot_longer(
    cols      = starts_with("SD_"),
    names_to  = "SD_num",
    values_to = "response"
  ) %>%
  mutate(sn = as.integer(gsub("SD_", "", SD_num))) %>%
  select(PID, sn, response)

pupil_df <- pupil_df %>%
  left_join(subj_sd_long, by = c("PID", "sn"))

# ---- Recode condition (gx) ----
pupil_df <- pupil_df %>%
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
  )

# ---- Recode experiment block labels ----
pupil_df <- pupil_df %>%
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
pupil_df <- pupil_df %>%
  rename(
    sn_n              = sn,
    trial_n_in_sn     = tnum,
    pupil_max_lat     = PMlat,
    pupil_max         = PMmag,
    pupil_maxp        = PMpmag,
    bk_during_trial   = bkhit,
    bk_pre_pupil_max  = bk_pre_Pmax
  )

# ---- Compute overall trial number and unique trial ID ----
pupil_df$trial_n <- 120 * (pupil_df$sn_n - 1) + pupil_df$trial_n_in_sn
pupil_df <- pupil_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n_in_sn, sep = "_"))

# ---- Select and order columns ----
pupil_df <- pupil_df %>%
  select(
    date, start_time, time, obsi, PID, gender, yob, SD_format, list,
    trial_ID, exp, response, sn_n, trial_n, trial_n_in_sn, cmnt, gx, type,
    pgoodet, pupil_max, pupil_maxp, pupil_max_lat,
    bk_during_trial, bk_pre_pupil_max
  )

pupil_df <- pupil_df %>%
  arrange(obsi, sn_n, trial_n_in_sn)

# ---- Save ----
write.csv(pupil_df, "ET_data/SD_leye_pupil500to1000_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_pupil500to1000_clean.csv")

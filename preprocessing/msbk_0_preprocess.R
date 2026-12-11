# =============================================================================
# msbk_0_preprocess.R - Clean trial-level microsaccade/blink RT data
# =============================================================================
# Input:  ET_data/SD_leye_msbk200to600_raw.csv, SD_participant_book.csv
# Output: ET_data/SD_leye_msbk200to600_clean.csv
#
# Description: Merges raw trial-level oculomotor event data with participant
# metadata. Creates the combined msbkRT variable (min of msRT and bkRT) and
# produces a tidy CSV ready for analysis.
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)

# setwd("path/to/repo") # Run from repository root

# ---- Load raw trial-level msbk data (left eye, 200–600 ms) ----
trials_df     <- read_csv("ET_data/SD_leye_msbk200to600_raw.csv")
trials_df$PID <- trials_df$obs

# ---- Merge with participant metadata ----
subj_df  <- read_csv("SD_participant_book.csv")
subj_sel <- subj_df %>%
  select(date, start_time, PID, list, SD_format, gender, yob)

merged_df <- trials_df %>%
  left_join(subj_sel, by = "PID")

# ---- Add per-session self-report response (pivoted from wide format) ----
subj_sd_long <- subj_df %>%
  select(PID, SD_1, SD_2, SD_3) %>%
  pivot_longer(
    cols      = starts_with("SD_"),
    names_to  = "SD_num",
    values_to = "response"
  ) %>%
  mutate(sn = as.integer(gsub("SD_", "", SD_num))) %>%
  select(PID, sn, response)

msbk_df <- merged_df %>%
  left_join(subj_sd_long, by = c("PID", "sn"))

# ---- Recode condition (gx) ----
msbk_df <- msbk_df %>%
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
msbk_df <- msbk_df %>%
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

# ---- Rename and compute trial-level variables ----
msbk_df$sn_n          <- msbk_df$sn
msbk_df$trial_n_in_sn <- msbk_df$tnum
msbk_df$trial_n       <- 120 * (msbk_df$sn - 1) + msbk_df$trial_n_in_sn

msbk_df <- msbk_df %>%
  mutate(trial_ID = paste(PID, sn_n, trial_n_in_sn, sep = "_"))

# ---- Compute combined msbkRT (first oculomotor event) ----
msbk_df$msbkRT  <- pmin(msbk_df$msRT, msbk_df$bkRT, na.rm = TRUE)
msbk_df$is_msbk <- ifelse(
  !is.na(msbk_df$msRT) & msbk_df$msbkRT == msbk_df$msRT, "ms",
  ifelse(!is.na(msbk_df$bkRT) & msbk_df$msbkRT == msbk_df$bkRT, "bk", NA)
)

# ---- Blink hit flag ----
# Computed before bkRT is overwritten
msbk_df$bkhit <- ifelse(is.na(msbk_df$bkRT), 0, 1)

# ---- Nullify msRT/bkRT if they are not the first event ----
msbk_df <- msbk_df %>%
  mutate(
    msRT = ifelse(!is.na(is_msbk) & is_msbk == "bk", NA, msRT),
    bkRT = ifelse(!is.na(is_msbk) & is_msbk == "ms", NA, bkRT)
  )

# ---- Select and order columns ----
msbk_df <- msbk_df %>%
  select(
    date, start_time, time, obsi, PID, gender, yob, SD_format, list,
    trial_ID, exp, response, sn_n, trial_n, trial_n_in_sn, cmnt, gx, type,
    pgoodet, msRT, msRTlast, mshit, bkRT, bkhit, msbkRT, is_msbk,
    sacamp, sacvel, sacvig, sacang
  )

msbk_df <- msbk_df %>%
  arrange(obsi, sn_n, trial_n_in_sn)

# ---- Save ----
write.csv(msbk_df, "ET_data/SD_leye_msbk200to600_clean.csv", row.names = FALSE)
message("Wrote: ET_data/SD_leye_msbk200to600_clean.csv")

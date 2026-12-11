# =============================================================================
# eeg_1_preprocess_epochs.R - Clean EEG epoch data and extract ERP components
# =============================================================================
# Input:  EEG_data/SD_EEG_Epoch_raw.csv
#         EEG_data/SD_EEG_C3C4_clean.csv
# Output: EEG_data/SD_EEG_Epoch_clean.csv
#         EEG_data/SD_EEG_C3C4_clean.csv (with component amplitudes/latencies)
#
# Description: Processes raw EEG epoch time-series from MATLAB. Filters filler
# trials, recodes conditions, computes C3/C4 channel average.
# Extracts three ERP components (P2, N2, P300) using
# per-participant, per-condition individualized peak detection (Luck, 2014):
#   1. Compute subject-average ERP per participant per condition
#   2. Find peak within broad search window
#   3. Extract single-trial mean amplitude in +/-25 ms around individual peak
# =============================================================================


rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)
library(mmand)

# setwd("path/to/repo") # Run from repository root

# ---- Load raw EEG epoch data ----
p_df <- read_csv("EEG_data/SD_EEG_Epoch_raw.csv") %>%
  # Remove filler trials (type == 4)
  filter(type != 4) %>%
  # Recode numeric condition labels to descriptive names
  mutate(
    type = case_when(
      type == 1 ~ "switch",
      type == 2 ~ "cued_switch",
      type == 3 ~ "no_switch"
    )
  ) %>%
  mutate(type = factor(type, levels = c("switch", "cued_switch", "no_switch"))) %>%
  filter(!is.na(type))

# ---- Extract PID from observer string ----
p_df$PID <- substr(p_df$obs, 1, 4)

# Hardcoded fix for mismatched PIDs
p_df <- p_df %>%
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

# ---- Rename columns ----
p_df <- p_df %>%
  rename(
    sn_n          = sn,
    trial_n_in_sn = eind,
  ) %>%
  group_by(PID) %>%
  mutate(sn_n = as.numeric(as.factor(sn_n))) %>%
  ungroup()

# ---- Compute trial ID and select columns ----
p_df <- p_df %>%
  mutate(
    trial_n  = 120 * (sn_n - 1) + trial_n_in_sn,
    trial_ID = paste(PID, sn_n, trial_n_in_sn, sep = "_")
  ) %>%
  select(PID, sn_n, trial_ID, type, time_ms, C3, C4)

# ---- Compute C3/C4 average ----
p_df <- p_df %>%
  mutate(
    C3C4 = rowMeans(across(c(C3, C4)), na.rm = TRUE)
  )

# ---- Artifact Rejection (±75 µV on baseline-corrected C3C4) ----
message("  Applying trial-level artifact rejection (±75 µV threshold)...")
tmp_bl <- p_df %>%
  filter(time_ms >= -100 & time_ms <= 0) %>%
  group_by(trial_ID) %>%
  summarise(bl = mean(C3C4, na.rm = TRUE), .groups = "drop")

bad_trials <- p_df %>%
  left_join(tmp_bl, by = "trial_ID") %>%
  mutate(C3C4_bc = C3C4 - bl) %>%
  group_by(trial_ID) %>%
  summarise(max_amp = max(abs(C3C4_bc), na.rm = TRUE), .groups = "drop") %>%
  filter(max_amp > 75 | is.infinite(max_amp)) %>%
  pull(trial_ID)

message(sprintf("  Dropped %d trials exceeding ±75 µV.", length(bad_trials)))
p_df <- p_df %>% filter(!trial_ID %in% bad_trials)

# ---- Save clean epoch data ----
write.csv(p_df, "EEG_data/SD_EEG_Epoch_clean.csv", row.names = FALSE)
message("Wrote: EEG_data/SD_EEG_Epoch_clean.csv")


# =============================================================================
# Extract ERP components using individualized peak detection
# =============================================================================
# Method (Luck, 2014): For each participant x condition, compute the subject-
# average ERP, find the peak within a broad search window, then extract
# single-trial mean amplitude in a +/-25 ms window centered on that peak.
# =============================================================================

message("Extracting ERP components with individualized peak detection...")

HALF_WINDOW <- 25  # +/-25 ms around individual peak

# ---- Component specifications ----
# electrode: which bipolar channel to use
# search:    broad search window (ms) for peak detection
# polarity:  "pos" = positive peak, "neg" = negative peak
# Note: P1 (O1/O2) is omitted. N1 is now evaluated on C3C4.
components <- list(
  n1   = list(electrode = "C3C4", search = c(100, 200), polarity = "neg"),
  p2   = list(electrode = "C3C4", search = c(150, 300), polarity = "pos"),
  n2   = list(electrode = "C3C4", search = c(200, 380), polarity = "neg"),
  p300 = list(electrode = "C3C4", search = c(250, 550), polarity = "pos")
)


# ---- Step 1: Per-trial baselines for each electrode ----
message("  Computing per-trial baselines...")

trial_baselines <- p_df %>%
  filter(time_ms >= -100 & time_ms <= 0) %>%
  group_by(trial_ID, PID, type) %>%
  summarise(
    C3C4_bl = mean(C3C4, na.rm = TRUE),
    .groups = "drop"
  )


# ---- Step 2: Subject-average ERP (baseline-corrected via linearity) ----
# mean(val - bl_i) = mean(val) - mean(bl_i) for each PID x type
message("  Computing subject-average ERPs...")

subj_avg <- p_df %>%
  group_by(PID, type, time_ms) %>%
  summarise(
    C3C4_avg = mean(C3C4, na.rm = TRUE),
    .groups = "drop"
  )

subj_bl <- trial_baselines %>%
  group_by(PID, type) %>%
  summarise(
    C3C4_bl_avg = mean(C3C4_bl, na.rm = TRUE),
    .groups = "drop"
  )

subj_avg <- subj_avg %>%
  left_join(subj_bl, by = c("PID", "type")) %>%
  mutate(
    C3C4_bc = C3C4_avg - C3C4_bl_avg
  )

# Apply 40 ms Gaussian smoothing before peak detection (sigma = 10 samples at 500 Hz)
srate <- 500
smooth_ms <- 40
sigma_samples <- (smooth_ms / 2) / (1000 / srate)

subj_avg <- subj_avg %>%
  group_by(PID, type) %>%
  mutate(
    C3C4_bc = mmand::gaussianSmooth(C3C4_bc, sigma_samples)
  ) %>%
  ungroup()



# ---- Step 3: Extract each component ----
# Accesses globals: p_df, subj_avg, trial_baselines, HALF_WINDOW
extract_component <- function(comp_name, spec) {

  elec    <- spec$electrode
  elec_bc <- paste0(elec, "_bc")
  elec_bl <- paste0(elec, "_bl")
  search  <- spec$search
  peak_fn <- if (spec$polarity == "pos") which.max else which.min

  # Find peak latency per PID x type from subject-average ERP
  peaks <- subj_avg %>%
    filter(time_ms >= search[1] & time_ms <= search[2]) %>%
    group_by(PID, type) %>%
    summarise(peak_lat = time_ms[peak_fn(.data[[elec_bc]])],
              .groups = "drop")

  # Extract trial-level amplitude in individualized window
  # First narrow to broadest possible time range, then join with peaks
  min_t <- search[1] - HALF_WINDOW
  max_t <- search[2] + HALF_WINDOW

  window_means <- p_df %>%
    filter(time_ms >= min_t & time_ms <= max_t) %>%
    left_join(peaks, by = c("PID", "type")) %>%
    filter(time_ms >= (peak_lat - HALF_WINDOW) &
           time_ms <= (peak_lat + HALF_WINDOW)) %>%
    group_by(trial_ID) %>%
    summarise(window_mean = mean(.data[[elec]], na.rm = TRUE),
              .groups = "drop")

  # Baseline-correct: amplitude = window_mean - baseline
  amps <- window_means %>%
    left_join(trial_baselines %>% select(trial_ID, bl = !!sym(elec_bl)),
              by = "trial_ID") %>%
    mutate(amp = window_mean - bl) %>%
    select(trial_ID, amp)

  # Rename columns to component-specific names
  amp_col <- paste0(comp_name, "_amp")
  lat_col <- paste0(comp_name, "_lat")
  names(amps)[2]  <- amp_col
  names(peaks)[3] <- lat_col

  message(sprintf("  %s: %d trials extracted (search %d-%d ms, %s peak on %s)",
                  toupper(comp_name), nrow(amps),
                  search[1], search[2], spec$polarity, elec))

  list(amps = amps, lats = peaks)
}

# Run extraction for all components
results <- lapply(names(components), function(nm) {
  extract_component(nm, components[[nm]])
})
names(results) <- names(components)

# ---- Step 3b: Extract fixed windows ----
message("  Extracting fixed windows for N1, P2, N2, P300...")

extract_fixed_window <- function(comp_name, min_t, max_t) {
  p_df %>%
    filter(time_ms >= min_t & time_ms <= max_t) %>%
    group_by(trial_ID) %>%
    summarise(window_mean = mean(C3C4, na.rm = TRUE), .groups = "drop") %>%
    left_join(trial_baselines %>% select(trial_ID, bl = C3C4_bl), by = "trial_ID") %>%
    mutate(!!paste0(comp_name, "_fix_amp") := window_mean - bl) %>%
    select(trial_ID, !!paste0(comp_name, "_fix_amp"))
}

fixed_windows <- list(
  n1   = c(125, 175),
  p2   = c(175, 225),
  n2   = c(250, 300),
  p300 = c(350, 400)
)

fix_results <- lapply(names(fixed_windows), function(nm) {
  extract_fixed_window(nm, fixed_windows[[nm]][1], fixed_windows[[nm]][2])
})
names(fix_results) <- names(fixed_windows)

# ---- Step 4: Append to trial-level dataset ----
message("  Appending to trial-level dataset...")

trial_df <- read_csv("EEG_data/SD_EEG_C3C4_clean.csv", show_col_types = FALSE)

# Drop existing component columns (safe for re-runs)
existing_cols <- c(paste0(names(components), "_fix_amp"),
                   paste0(names(components), "_amp"),
                   paste0(names(components), "_lat"))
trial_df <- trial_df %>% select(-any_of(existing_cols))

# Convert type to character for joining
trial_df <- trial_df %>% mutate(type = as.character(type))

# Join individualized peak amplitudes (by trial_ID)
for (nm in names(results)) {
  trial_df <- trial_df %>% left_join(results[[nm]]$amps, by = "trial_ID")
}
# Join fixed window amplitudes (by trial_ID)
for (nm in names(fix_results)) {
  trial_df <- trial_df %>% left_join(fix_results[[nm]], by = "trial_ID")
}

# Join latencies (by PID x type — one value per participant per condition)
for (nm in names(results)) {
  lat_df <- results[[nm]]$lats %>%
    mutate(type = as.character(type))
  trial_df <- trial_df %>%
    left_join(lat_df, by = c("PID", "type"))
}


write.csv(trial_df, "EEG_data/SD_EEG_C3C4_clean.csv", row.names = FALSE)
message("Appended ERP components to EEG_data/SD_EEG_C3C4_clean.csv")
message("New columns: p300_fix_amp, ",
        paste(c(paste0(names(components), "_amp"),
                paste0(names(components), "_lat")), collapse = ", "))

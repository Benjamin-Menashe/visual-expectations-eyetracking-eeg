# Expectation-Management Cues Attenuate Oculomotor Inhibition Induced by Visual Stimulus Transitions

**Authors:** Benjamin Menashe, Oren Kadosh, Itai Lilling, Yoram S. Bonneh, Michal Ben-Shachar (Bar-Ilan University)  
**Preprint:** [PsyArXiv (`4jch9_v1`)](https://osf.io/preprints/psyarxiv/4jch9_v1)

---

## Overview

Simultaneous 500 Hz eye-tracking (microsaccades, blinks, pupillometry) and EEG study ($N = 30$; EEG subset $N = 26$) testing whether top-down expectation-management warning cues modulate processing costs of visual stimulus transitions (`no_switch` vs. `cued_switch` vs. `switch`):

- **Oculomotor Inhibition (OMI):** Preemptive switch cues significantly attenuate transition-induced microsaccade/blink inhibition (`msRT` / `msbkRT`).
- **Pupillometry & EEG P300:** Contrasts dissociate oculomotor inhibition from pupil dilation (`750–1000 ms` / peak dilation) and parietal-central P300 amplitude (`C3/C4`), including trial-level cross-modal mixed-effects modeling (`eeg_5_msbk_model.R`).

![Oculomotor Inhibition Results](figs/Figure_1_ms_combined.png)
![EEG P300 Results](figs/Figure_3_eeg.png)

---

## Dependent Variables

| Measure | Description | Analysis Window |
| :--- | :--- | :--- |
| **`msbkRT` / `msRT` / `bkRT`** | Latency to first microsaccade or blink (`msbk`), microsaccade (`ms`), or blink (`bk`) | 200–600 ms |
| **`pupil_pct`** | Mean baseline-corrected pupil dilation (% change vs. `-100..0 ms`) | 750–1000 ms |
| **`pupil_maxp` / `pupil_lat`** | Peak smoothed pupil dilation (% change) and peak latency | 400–1000 ms |
| **`p300_amp` / `p300_lat`** | Individualized baseline-corrected P300 amplitude & peak latency (`C3/C4`) | 250–550 ms |

---

## Repository Structure

```text
visual-expectations-eyetracking-eeg/
├── EEG_data/
│   ├── SD_EEG_C3C4_clean.csv              # Trial-level P300 & ERP component measures
│   └── SD_EEG_Epoch_clean.zip             # 500 Hz C3/C4 EEG epochs (CSV inside zip)
├── ET_data/
│   ├── SD_leye_msbk200to600_clean.csv     # Trial-level microsaccade & blink RTs (left eye)
│   ├── SD_leye_pupil500to1000_clean.csv   # Trial-level pupil dilation measures (left eye)
│   ├── SD_leye_msbkEpoch_clean.zip        # 500 Hz microsaccade/blink epochs (CSV inside zip)
│   └── SD_leye_pupilEpoch_clean.zip       # 500 Hz pupil size epochs (CSV inside zip)
├── preprocessing/                         # Reference R preprocessing & MATLAB extraction scripts
├── supp/                                  # Supplementary LME scripts & stat summaries
├── figs/                                  # Manuscript & supplementary PNG figures
├── stats/                                 # LME model summaries (.txt)
├── dataframes_codebook.txt                # Variable definitions for all included dataframes
├── utils_analysis.R                       # Shared outlier trimming, LME, and export helpers
├── utils_plotting.R                       # Shared palettes, bar/identity/ribbon plot helpers
├── eeg_{2..5}_*.R                         # EEG epoch plots, LME, and cross-modal P300~msRT model
├── msbk_{2..6}_*.R                        # Microsaccade/blink epoch plots, LME, and figure panels
└── pupil_{2..5}_*.R                       # Pupil time-course plots, LME, and figure panels
```

---

## Running the Code

1. Set your R working directory to the repository root (no hardcoded user paths remain).
2. `readr::read_csv()` natively reads the compressed `.zip` 500 Hz epoch files in `EEG_data/` and `ET_data/`.
3. For any modality (`eeg_`, `msbk_`, `pupil_`), run scripts **2 → 3 → 4 (→ 5 / 6)** in numbered order:
   - `2`: Plot 500 Hz epoch time-courses (saves `.png` and intermediate `.rds` plot objects in `figs/`).
   - `3`: Run LME models (`lme4` + `emmeans` Tukey contrasts; saves `.txt` summaries in `stats/`).
   - `4`–`6`: Combine panel plots into manuscript figures (`eeg_5_msbk_model.R` runs the cross-modal `P300 ~ msRT` LME).

---

## Privacy & Anonymization Notes

- Raw unaggregated MATLAB/EEG/ET exports, unused right-eye (`reye`) files, participant logbooks, and all demographic/session columns (`date`, `start_time`, `gender`, `yob`) have been stripped.
- Only anonymized left-eye and EEG clean datasets required to reproduce the manuscript analyses and figures are included.

# Mastication and single-leg stance: MATLAB analysis code

This repository contains selected MATLAB analysis scripts for the manuscript **“Chewing-related changes in ankle muscle activity and spectral power are modulated by oral anesthesia during single-leg stance”**.

**Preprint:** [bioRxiv, version 1](https://www.biorxiv.org/content/10.64898/2026.11.23.768621v1) · DOI: `10.64898/2026.11.23.768621`.

It includes source code only: the original working directory, study data, and analysis outputs are not included. Folders group scripts by analysis stage, and script names describe their purpose.

| Folder | Contents |
| --- | --- |
| [01_preprocessing](01_preprocessing/) | sEMG import, cleaning, and epoching; CoP trial segmentation |
| [02_trial_alignment](02_trial_alignment/) | Canonical trial map, multimodal inventory, and analysis mask |
| [03_outcome_metrics](03_outcome_metrics/) | CoP, sEMG amplitude, and TA–GM coactivation |
| [04_time_frequency](04_time_frequency/) | Trial-level power, instruction-aligned maps, cluster tests, and ROI extraction |
| [05_statistics](05_statistics/) | Condition effects, frequency-band group comparisons, and multimodal associations |
| [06_figures](06_figures/) | Main and supplementary figure scripts |
| [07_sensitivity](07_sensitivity/) | sEMG model checks and onset-aligned TF analysis |
| [utilities](utilities/) | Shared configuration and input helpers |

## Setup and external inputs

In MATLAB, add the repository and its subfolders to the path. Set `SLST_WORK_ROOT` to a **separate working copy** that contains `Files/` and `final/`. These are folders in the external working copy, not in this repository. The scripts retain the original input and output paths and filenames so they can use archived study files. Use a working copy to avoid overwriting archived results, and keep all data and outputs outside the repository.

```matlab
addpath(genpath(pwd))  % Run from the repository root.
setenv('SLST_WORK_ROOT', '/path/to/study-working-copy')
```

For steps that require them, set the following variables to authorized files kept outside version control:

- **`SLST_COHORT_FILE`**: CSV with `Stage,Subject,Group,AlternateChannels`. Include only the records used at each stage. Valid `Stage` values are `bdf_import`, `bipolar`, `clean`, `onset`, `epochs`, `normalization`, `line_noise`, `tf`, and `cop_segment`. Inputs can differ by stage. `AlternateChannels` (0/1) selects the documented alternate channel configuration for BDF import and bipolar derivation. `Group` must be `anesthesia` or `placebo` for `line_noise` and `cop_segment`; it may be left blank for other stages. Do not infer group assignment from participant keys.
- **`SLST_ELECTRODE_LOCATIONS`**: Path to the EEGLAB channel-location file, required only by `import_semg_bdf`. BDF import requires EEGLAB and BIOSIG. File-specific reconstruction, merging, and corrections that preceded the archived SET inputs are not included.
- **`SLST_COP_DECISIONS_FILE`**: CSV with `Subject,Block,ExperimentalTrial,CoPIncluded,MappingMethod,MappingConfidence,ExclusionReason`. To rebuild the canonical trial table from the inventories, include one row per protocol trial, including excluded trials. `ExperimentalTrial` determines trial order. Set `CoPIncluded` to 0 or 1, supply a reason for each exclusion, and use consistent mapping method and confidence values within each block. This file is not needed when starting from the authorized, precomputed canonical trial mask.

Obtain any required archived CoP ellipse tables, comparison files, trial tables, signals, or analysis outputs through the study's authorized access process. Do not substitute empty tables for required inputs. The scripts read participant keys from external inputs without relying on a specific naming convention. No participant lists or individual inclusion and exclusion decisions are included here. **Do not upload study inputs or generated outputs alongside the code.**

## Analysis workflow

Start at the stage supported by your authorized inputs. The sequences below show dependencies; they are not a single command to rerun the study from raw recordings.

1. **Preprocessing.** For sEMG, follow `import_semg_bdf` → `derive_bipolar_semg` → `preprocess_bipolar_semg` → `detect_slst_onsets` → `extract_extended_semg_blocks` → `normalize_semg_epochs`. Standard BDF import is provided as a methodological reference and was not verified against every raw BDF. `plot_semg_line_noise_qc` assesses signal quality. For CoP, `segment_cop_recordings` calls `review_cop_trial_segments` for interactive review. It reads force-platform CSVs with `COPx` (`COPy` is also used for subsequent metrics) sampled at 1,000 Hz.
2. **Trial alignment.** With the required inventories and review decisions, run `build_canonical_trial_map` → `build_semg_cop_trial_inventory` → `build_analysis_trial_mask`. Use the archived trial mask if starting from that intermediate stage.
3. **Outcome metrics and condition comparisons.** For CoP, run `build_cop_trial_metrics`, which calls `recompute_cop_trial_metrics` and uses archived ellipse-area values. Then run `normalize_cop_to_baseline` before `fit_cop_condition_models`. `summarize_cop_absolute_changes` reports changes in original units. For sEMG, run `compute_semg_amplitude` → `normalize_semg_amplitude_to_baseline` and `compute_semg_coactivation` → `reference_semg_coactivation_to_baseline`. Both branches feed `fit_semg_condition_models` and `plot_semg_condition_effects`. `check_semg_model_robustness` provides sensitivity checks.
4. **Instruction-aligned TF analysis.** Run `compute_trial_tf_power` → `audit_tf_trial_matches` → `build_instruction_aligned_tf_maps` → `test_instruction_aligned_tf_clusters`. The resulting contrast mask feeds `summarize_tf_roi_band_changes` → `test_tf_band_group_differences`, and separately `extract_trial_tf_roi_metrics`. The main TF figure scripts are `plot_tf_group_contrast`, `plot_tf_group_maps`, and `plot_tf_band_group_differences`.
5. **Multimodal associations.** For within-block sEMG–sway associations, run `fit_within_block_semg_sway` → `test_semg_sway_slope_changes` → `plot_semg_sway_associations`. For trial-level TF–sway, run `fit_within_block_tf_sway` and `fit_within_block_tf_band_sway`; the whole-ROI fit supplies the matched trials for `test_tf_sway_slope_changes`. For participant-level changes, `prepare_participant_tf_sway_changes` and the band-level matched trial table supply inputs for `fit_participant_tf_sway_changes` and `plot_participant_tf_sway_associations`. `fit_participant_tf_coactivation_changes` estimates the exploratory association between changes in TF power and co-contraction index (CCI).
6. **Onset-aligned TF sensitivity analysis.** Run `audit_tf_onset_markers` and `build_onset_aligned_tf_maps('full')` using the validated instruction-aligned inputs. Pass the resulting full-cohort map file to `test_onset_aligned_tf_clusters`, then pass its permutation output to `plot_onset_aligned_tf_clusters`.

The scripts are not a standalone package. Statistical analyses require Statistics and Machine Learning Toolbox, signal processing uses Signal Processing Toolbox, and parts of the TF workflow require Image Processing Toolbox. Steps that read SET files require EEGLAB. These dependencies and the study inputs are not bundled with the code.

## Preprocessing checks

- **sEMG:** Bipolar derivation was checked against archived monopolar SET files in three cases spanning both channel configurations. The bipolar signals matched exactly at the saved precision. Cleaning, onset detection, block extraction, and normalization were then rerun from the bipolar SET files. All 144 onset markers and the dimensions and timing of 144 normalized epochs were reproduced; the maximum difference in normalized amplitude was below `4e-6`. This was a subset check, not a full-cohort reproduction from raw BDF files.
- **CoP:** The detector proposes segments from a filtered signal (0.05–5 Hz band-pass and 100 ms smoothing) and applies a 0.30 s offset to automatically detected starts. The saved segments retain the original coordinates. The reviewer can accept or reject candidates and add start points manually, which are flagged as such. The analysis uses the first 3 s of each accepted segment. To reproduce the original analysis, use the archived segments rather than conducting a new manual review. Trial-level decisions are not distributed.

## Analysis conventions

- In the CoP and sEMG analyses, `B1`, `B2`, and `B3` denote Baseline, No-chew, and Chew. Amplitude and coactivation use 0–3 s and 0.2–3.2 s after onset, respectively.
- TF power is referenced to −1.0 to −0.4 s before the instruction, not to the Baseline block. The main analysis is aligned to the instruction. The sensitivity analysis is aligned to each trial's SLST onset without changing the power reference.
- Trial-level and participant-level TF–sway models address different questions. The participant-level figure uses proportional sway-area models, not the results in cm² from the trial-matching script.

# Mastication and single-leg stance: MATLAB analysis code

This repository contains selected MATLAB analysis scripts for the manuscript **“Chewing-related changes in ankle muscle activity and spectral power are modulated by oral anesthesia during single-leg stance”**.

It includes source code only: the original working directory, study data, and analysis outputs are not included. Script and folder names are retained so they can be matched to the original analysis workflow.

## Setup and external inputs

In MATLAB, add the repository and its subfolders to the path. Set `SLST_WORK_ROOT` to a **separate working copy** that contains `Files/` and `final/`. The scripts use the original subfolder structure to read inputs and write outputs. Use a working copy to avoid overwriting archived results, and keep all data and outputs outside the repository.

```matlab
addpath(genpath(pwd))  % Run from the repository root.
setenv('SLST_WORK_ROOT', '/path/to/study-working-copy')
```

For steps that require them, set the following variables to authorized files kept outside version control:

- **`SLST_COHORT_FILE`**: CSV with `Stage,Subject,Group,AlternateChannels`. Include only the records used at each stage. Valid `Stage` values are `bdf_import`, `bipolar`, `clean`, `onset`, `epochs`, `normalization`, `line_noise`, `tf`, and `cop_segment`. Inputs can differ by stage. `AlternateChannels` (0/1) selects the documented alternate channel configuration for BDF import and bipolar derivation. `Group` must be `anesthesia` or `placebo` for `line_noise` and `cop_segment`; it may be left blank for other stages. Do not infer group assignment from participant keys.
- **`SLST_ELECTRODE_LOCATIONS`**: Path to the EEGLAB channel-location file, required only by `extraer_semg_desde_bdf`. BDF import requires EEGLAB and BIOSIG. File-specific reconstruction, merging, and corrections that preceded the archived SET inputs are not included.
- **`SLST_COP_DECISIONS_FILE`**: CSV with `Subject,Block,ExperimentalTrial,CoPIncluded,MappingMethod,MappingConfidence,ExclusionReason`. To rebuild the canonical trial table from the inventories, include one row per protocol trial, including excluded trials. `ExperimentalTrial` determines trial order. Set `CoPIncluded` to 0 or 1, supply a reason for each exclusion, and use consistent mapping method and confidence values within each block. This file is not needed when starting from the authorized, precomputed canonical trial mask.

Obtain any required archived CoP ellipse tables, comparison files, trial tables, signals, or analysis outputs through the study's authorized access process. Do not substitute empty tables for required inputs. The scripts read participant keys from external inputs without relying on a specific naming convention. No participant lists or individual inclusion and exclusion decisions are included here. **Do not upload study inputs or generated outputs alongside the code.**

## Analysis workflow

| Stage | Scripts and execution order |
| --- | --- |
| sEMG preprocessing and quality control | In `EEG/pipeline_emg/Nov 2025/`: standard BDF import → bipolar derivation → cleaning → onset detection → extended blocks → epoch normalization for amplitude and coactivation. `QC_lineNoise_suppFigure_v7` assesses signal quality. The standard BDF import is provided as a methodological reference; it was not verified against every raw BDF. |
| CoP segmentation | `EEG/final/01_codigo/preprocesamiento_cop/segmentar_cop_estudio.m` calls `detectar_y_segmentar_SLST.m`. It reads force-platform CSVs with `COPx` (`COPy` is also used for subsequent metrics), sampled at 1,000 Hz. Review is interactive. Use a new external folder to avoid overwriting archived segments. |
| Trial matching and CoP metrics | In `EEG/final/01_codigo/`, `build_canonical_trial_map` reads trial inventories and external review decisions. `PASO_01_crear_tabla_posturo_canonica` and its helper build the metrics tables. Final ellipse-area values come from the archived tables. `IT1_POSTURO_01/02/03` covers normalization, statistical inference, and summaries in original units. The scripts that build the multimodal inventory and trial mask are under `Proyecto/`. |
| sEMG amplitude and coactivation | `PASO_EMG_01` → `PASO_EMG_02C`; `PASO_EMG_04` → `PASO_EMG_07`. Both branches feed `PASO_EMG_12B` and the v4 figure script. `PASO_EMG_09` runs model sensitivity analyses. |
| Main time–frequency (TF) analysis | `TF_Final_perTrial` → `PASO_EMG_TF_01/02/03`. Using the contrast mask, run `PASO_EMG_TF_06` and `IT1_TF_12` for band and group analyses, and `PASO_EMG_TF_07` for trial-level metrics. The figure combines the v5 interaction, separate group maps, and v5 frequency-band plots. |
| Associations with sway and coactivation | For sEMG–sway, use `IT1_ASOC_02/03` and the v6 figure script. For trial-level TF–sway, use `IT1_ASOC_TF_01/02/09`. For participant-level changes, `IT1_ASOC_TF_03` matches trials; the log-scale model in v2 supplies the fit for the v7 figure. `PASO_INTEGRACION_04` estimates the association between TF power and the co-contraction index (CCI). |
| Onset-aligned TF sensitivity analysis | `IT2_TF_01` audits event markers. `IT2_TF_02_reconstruir_mapas('full')` reconstructs cohort maps from the authorized inputs. Pass the resulting full-cohort file to `IT2_TF_03_permutation_SLST_onset`, then pass the permutation output to `IT2_TF_06_figura_estilo_anterior`. |

The scripts are not a standalone package. Statistical analyses require Statistics and Machine Learning Toolbox, signal processing uses Signal Processing Toolbox, and parts of the TF workflow require Image Processing Toolbox. Steps that read SET files require EEGLAB. These dependencies and the study inputs are not bundled with the code.

## Preprocessing checks

- **sEMG:** Bipolar derivation was checked against archived monopolar SET files in three cases spanning both channel configurations. The bipolar signals matched exactly at the saved precision. Cleaning, onset detection, block extraction, and normalization were then rerun from the bipolar SET files. All 144 onset markers and the dimensions and timing of 144 normalized epochs were reproduced; the maximum difference in normalized amplitude was below `4e-6`. This was a subset check, not a full-cohort reproduction from raw BDF files.
- **CoP:** The detector proposes segments from a filtered signal (0.05–5 Hz band-pass and 100 ms smoothing) and applies a 0.30 s offset to automatically detected starts. The saved segments retain the original coordinates. The reviewer can accept or reject candidates and add start points manually, which are flagged as such. The analysis uses the first 3 s of each accepted segment. To reproduce the original analysis, use the archived segments rather than conducting a new manual review. Trial-level decisions are not distributed.

## Analysis conventions

- In the CoP and sEMG analyses, `B1`, `B2`, and `B3` denote Baseline, No-chew, and Chew. Amplitude and coactivation use 0–3 s and 0.2–3.2 s after onset, respectively.
- TF power is referenced to −1.0 to −0.4 s before the instruction, not to the Baseline block. The main analysis is aligned to the instruction. The sensitivity analysis is aligned to each trial's SLST onset without changing the power reference.
- Trial-level and participant-level TF–sway models address different questions. The v7 participant-level figure uses proportional sway-area models, not the results in cm² from the trial-matching script.

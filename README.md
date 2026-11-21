# OPM-MMG in an unshielded environment – analysis scripts and CAD files

Analysis scripts and CAD model of the master's thesis "Feasibility and
Performance Evaluation of OPM-Based Magnetomyography in Unshielded
Environments". The magnetomyogram (MMG) of the tibialis anterior (TA) of four
participants was recorded with an optically pumped magnetometer (OPM) without
magnetic shielding. The surface EMG (sEMG) and the ankle torque were recorded
at the same time as references. The CAD model shows the test setup used for the measurements.

## Repository structure

```
README.md
matlab/
  analyze_single_measurement.m      analysis of one measurement (ramp contractions)
  run_all.m                         runs the analysis for all recordings
  compare_positions.m               comparison of the sensor positions C1–C3
  compare_orientations.m            comparison of the orientations N, E, S, W
  compare_force_levels.m            comparison of 30, 50 and 70 % MVC
  analyze_sustained_contraction.m   sustained contraction to task failure
cad/
  01_setup.sldasm                   SolidWorks model of the measurement setup
  <subfolders>/                     parts and subassemblies
```

The measurement data are not part of this repository.

## Research questions

The following table lists the research questions and the scripts used to
answer them.

| Research question | | Script |
|---|---|---|
| A Feasibility | Can muscle activity be distinguished from the noise floor in the MMG recorded in an unshielded laboratory? | `analyze_single_measurement.m` |
| B Performance | How well does the MMG amplitude reflect the generated torque compared with the sEMG? | `analyze_single_measurement.m`, `compare_force_levels.m` |
| C Exploratory | How do the sensor position and the orientation relative to the geomagnetic field affect the MMG? | `compare_positions.m`, `compare_orientations.m` |
| | Does the MMG reflect the changes of the muscle during fatigue? | `analyze_sustained_contraction.m` |

## Recordings

The EMG is the reference throughout: it is recorded at the same time, from the
same muscle and at the same place in all configurations. EMG and MMG are stored
in separate files and synchronized via the PPS (pulse per second) signal. The
`.mat` file contains the data of the amplifier (EMG, torque and PPS), the
`.csv` file the MMG with its time stamps.

---

# MATLAB analysis

## Scripts

| Script | Purpose | Reads | Writes |
|---|---|---|---|
| `analyze_single_measurement.m` | Analysis of one measurement (ramp contractions): synchronization, transients, phases, SNR, detection (AUC, d'), spectral validity, amplitude vs. torque, torque estimation – for the EMG, the MMG with transients kept and the MMG with transients removed | `.mat` (EMG, torque) + `.csv` (MMG) | `results_summary*.csv` |
| `run_all.m` | Runs `analyze_single_measurement.m` for all recordings in its job table (batch mode, no figures) | job table | via the analysis script |
| `compare_positions.m` | Compares the sensor positions 1, 2 and 3 (C1–C3) over all participants | `results_summary.csv`, `results_summary_contractions.csv` | console, figures, `appendix_key_values.xlsx` |
| `compare_orientations.m` | Same comparison for the orientations N, E, S and W; additionally a common y axis for noise floor and plateau amplitude | as above | as above |
| `compare_force_levels.m` | Pools 30, 50 and 70 % MVC: detection per level, plateau amplitude, amplitude vs. torque over 0–70 % MVC | `results_summary.csv`, `results_summary_contractions.csv`, `results_summary_windows_*.csv` | console, figures |
| `analyze_sustained_contraction.m` | Stand-alone analysis of the sustained contraction to task failure: MDF/MNF and amplitude trends, band power, noise checks | `.mat` + `.csv` | console, figures, `fatigue_results.csv` |

## Workflow

```
1  run_all.m                       -> results_summary*.csv in every recording folder
2  compare_positions.m             -> positions     (01_positions)
   compare_force_levels.m          -> force levels  (02_force_levels)
   compare_orientations.m          -> orientations  (03_orientations)
3  analyze_sustained_contraction.m -> fatigue       (04_fatigue, independent of 1 and 2)
```
1. Run the comparison scripts. They only collect and pool the values of
   step 1, so all numbers are identical to those of the main analysis.
2. Run `analyze_sustained_contraction.m` with the files set under SETTINGS.

To look at a single measurement with figures, run
`analyze_single_measurement.m` directly (manual mode) and set `emgMatFile`,
`mmgCsvFile`, `resultsCsv`, `targetPlateauValue` and `keepContr` under
SETTINGS.

## Data

### Folder structure

```
OMGdata\
  01_positions\<participant>\1, 2, 3          positions 1, 2, 3 (C1–C3) at 30 % MVC
  02_force_levels\<participant>\30%\1         30, 50 and 70 % MVC at position 2 (C2)
                                50%\1
                                70%\1
  03_orientations\<participant>\N, E, S, W    orientations N, E, S, W at 30 % MVC, position 2 (C2)
  04_fatigue\fatigue                          sustained contraction to task failure, position 2 (C2)
```

Each recording consists of two files with the same name, e.g. `P1\2.mat` and
`P1\2.csv`.

### Input files

| File | Content |
|---|---|
| `.mat` | Variable `Data`; `Data{1}` = samples × channels at 2048 Hz. Channel 1 EMG (µV), 2 PPS (synchronization pulse), 5 performed path (torque, % MVC), 6 requested path (target, % MVC) |
| `.csv` | 500 Hz. Column 1 time (s), column 2 MMG (nT/cm) |

## Results files

The first three files are written by `analyze_single_measurement.m` into the
folder given by `resultsCsv` (batch mode: the folder of the recording);
`fatigue_results.csv` is written by `analyze_sustained_contraction.m`. Rows of
a measurement that is analysed again are replaced. If the columns have
changed, the old file is renamed to `*_old.csv`.

`<sig>` = `EMG`, `MMG_kept` (transients kept) or `MMG_removed` (transients
removed). Units: EMG in µV, MMG in nT/cm, torque in % MVC.

### `results_summary.csv` – one row per measurement

| Columns | Meaning |
|---|---|
| `Measurement` | measurement name |
| `SNR_<sig>` | plateau RMS / rest RMS (dB), no noise removed |
| `AUC_<sig>`, `dprime_<sig>` | detection of plateau vs. rest windows, 0.5 s windows |
| `LowBand_<sig>`, `HighBand_<sig>` | plateau/rest power (dB), 1–20 Hz and 20 Hz to filter limit |
| `R2cv_<sig>`, `R2cvQuad_<sig>` | R² of amplitude vs. torque, linear / quadratic, leave one contraction out (rise and fall windows) |
| `RMSE_<sig>`, `RMSE_Baseline` | error of the torque estimated from the amplitude (% MVC); baseline = mean torque |
| `Noise_<sig>`, `PlAmp_<sig>` | rest RMS; plateau amplitude with the rest noise power removed |
| `AUC_<sig>_w<len>`, `dprime_<sig>_w<len>` | detection for the window lengths 0.1, 0.25, 0.5, 1 and 2 s (`0p1` = 0.1 s) |
| `MinWin_AUC90_<sig>` | shortest window with AUC ≥ 0.9 (NaN = not reached) |
| `Nrest_<sig>`, `Nplat_<sig>` | number of rest / plateau windows (0.5 s) |
| `Transients_n`, `Transient_interval_median_s`, `Transient_peak_mean`, `Transient_peak_x_restRMS` | transients in the MMG |
| `Removed_pct`, `Removed_rest_pct`, `Removed_plateau_pct` | share of MMG samples removed (%) |
| `Sync_lag_ms`, `Sync_r` | lag of the MMG envelope vs. the EMG envelope (+ = MMG later) and correlation |
| `Track_RMSE`, `Track_CV_pct` | torque tracking in the plateaus |
| `N_rise`, `N_plateau`, `N_fall` | number of windows in the performance analysis |

R2cv and RMSE are NaN for measurements with fewer than three contractions.

### `results_summary_contractions.csv` – one row per contraction

`Measurement`, `Contraction` and per contraction: `SNR_<sig>`, `AUC_<sig>`,
`dprime_<sig>`, `LowBand_<sig>`, `HighBand_<sig>`, `RMSE_<sig>` (error of the
left-out contraction), `RMSE_Baseline`, `Noise_<sig>` (the same for all
contractions of a measurement), `PlAmp_<sig>`, `Track_RMSE`, `Track_CV_pct`.

### `results_summary_windows_<measurement>.csv` – analysis windows

One row per 0.5 s window (50 % overlap) inside the contractions:
`Contraction`, `Phase` (2 rise, 3 plateau, 4 fall), `Torque` (mean, % MVC),
`Measurement`, `Target`, `AmpAbs_EMG`, `AmpAbs_MMG` (amplitude with the rest
noise removed, MMG with transients removed). Used by `compare_force_levels.m`.

### `fatigue_results.csv` – sustained contraction

One row per measurement: hold duration and task failure, data quality
(tracking, synchronization, transients, removed shares, noise floor), SNR
(whole hold, first and last 10 %), the initial value (`Init_`), change (`Chg_`,
%) and R² (`R2_`) of each trend, the band power change in 20–60 Hz and
60–240 Hz, and the noise checks (`Hi_*`, `Post_*`).

## Requirements

- MATLAB R2020a or newer (`boxchart`, `tiledlayout`)
- Signal Processing Toolbox
- Statistics and Machine Learning Toolbox
- All scripts in one folder or on the MATLAB path (`run_all.m` calls the
  analysis script by its name)
- The paths in the scripts contain the placeholder `<path to OMGdata>`.
  Replace it with the path of your data folder before running a script
  (in `run_all.m` only `B`, in the other scripts the paths under SETTINGS).

---

# CAD files

The measurement setup is modelled in SolidWorks 2025.

```
cad/
  01_setup.sldasm      complete setup (top-level assembly)
  <subfolder>/         parts (.sldprt) and subassemblies (.sldasm)
  ...
```

- Open `01_setup.sldasm`; it combines all parts and subassemblies from the
  subfolders.
- Keep the folder structure unchanged and download the whole `cad` folder.
  SolidWorks finds the referenced files by their path relative to the
  assembly; if files are moved or renamed, the assembly shows them as
  missing.
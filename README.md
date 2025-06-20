# Fetal ECG Toolbox

A MATLAB toolbox for **non-invasive fetal ECG (fECG) extraction** and **ECG morphology
analysis** (R-peak / QRS detection, T-wave end localization, and QT estimation) from
abdominal and standard ECG recordings.

The core method combines **time-frequency analysis** (short-time Fourier transform and
synchrosqueezing) with **optimal singular-value shrinkage** to separate the maternal and
fetal cardiac signals, track their instantaneous heart rates, and reconstruct clean,
beat-by-beat waveforms. It was developed for and evaluated on the PhysioNet / Computing in
Cardiology (CinC) fetal ECG challenges and related public databases.

## What it does

- **Fetal & maternal heart-rate tracking** — estimates the maternal and fetal instantaneous
  heart rate from a time-frequency representation (`Extract_mhr.m`, `Extract_fhr.m`,
  `CurveExt_M.m`, `RRconstraint.m`).
- **Signal decomposition / denoising** — applies optimal shrinkage of singular values
  (white and colored noise variants) to recover individual maternal and fetal beats
  (`ECG_shrinkage*.m`, `optimal_shrinkage*.m`, `fECG_shrinkage*.m`, `mbeats_extract_real.m`,
  `fbeats_extract_real.m`).
- **Time-frequency engine** — STFT with instantaneous-frequency reassignment and
  synchrosqueezing (`STFT_IFD_fast.m`, `synchrosqueeze1win.m`, `cepstrum_convert.m`).
- **R-peak / QRS detection** — multiple detectors and a signal-quality-based fusion
  (`extract_Rpeaks_Su.m`, `findrpk_elgendi.m`, `elgendi_pt.m`, plus the `peak-detector-master`
  package from the PhysioNet/CinC 2014 challenge).
- **T-wave end & QT analysis** — T-wave end localization and QT-interval estimation
  (`ecgtwave/twaveloc` by Qinghua Zhang, `detect_Tend_*.m`, `EstQT.m`, `find_pqrst.m`).
- **Signal Quality Indices (SQI)** — beat-matching and quality scoring used to weight or
  switch between channels (`detect_bsqi.m`, `detect_sqi_monica.m`, `Bxb_compare*.m`).
- **Simulation & evaluation scripts** — end-to-end experiments on simulated and real data
  (`cinc_shrinkage_final*.m`, `nifeadb_shrinkage_*.m`, `simulation_ch2*.m`).

## Repository layout

| Folder | Contents |
|--------|----------|
| `decomposition code/` | Core fECG extraction: shrinkage, time-frequency analysis, HR tracking, T-wave detection, SQI. |
| `ecgtwave/twaveloc/` | R-peak detection and T-wave end localization (Qinghua Zhang), with QT-database demos. |
| `peak-detector-master/` | QRS / pulse detector with SQI fusion (PhysioNet/CinC 2014 challenge code). |
| `mcode/` | The WFDB MATLAB Toolbox (PhysioNet) for reading records and annotations. |
| `fecgsyn/` | FECGSYN — fetal ECG simulator used to generate test signals. |
| `cinc2013/` | Files relating to the CinC 2013 fetal ECG challenge set. |
| `*.m` (top level) | Experiment / batch scripts driving the full pipeline. |

> **Note:** The large signal databases (PhysioNet QT data, abdominal ECG records, simulated
> recordings) and compiled binaries are **not** included in this repository — see
> `.gitignore`. Download the source data from [PhysioNet](https://physionet.org) and place it
> in the corresponding folders before running the demos.

## Requirements

- MATLAB (Signal Processing Toolbox recommended)
- The WFDB Toolbox in `mcode/` for reading PhysioNet records/annotations
- Public datasets from PhysioNet (e.g. the QT Database and the non-invasive fetal ECG /
  abdominal-and-direct fetal ECG databases) for the demo and evaluation scripts

## Usage

1. Add the toolbox folders to the MATLAB path (`addpath(genpath(...))`).
2. Download the required PhysioNet database(s) and point the relevant path variables to them
   (for the T-wave demos, edit the data-path setting noted in `ecgtwave/readme.txt`).
3. Run a pipeline script — for example one of the `cinc_shrinkage_final*.m` experiments — to
   extract fetal/maternal beats and heart rate and to evaluate against reference annotations.

## Attribution & licenses

This toolbox bundles and builds on several third-party packages, each under its own license:

- **T-wave end localization** (`ecgtwave/twaveloc`) by Qinghua Zhang — CeCILL license.
- **WFDB MATLAB Toolbox** (`mcode`) — PhysioNet, GPL.
- **peak-detector** (`peak-detector-master`) — PhysioNet/CinC 2014 challenge entry (see its
  `LICENSE`).
- **FECGSYN** (`fecgsyn`) — fetal ECG simulator (see its `LICENSE`).

Please retain the original license notices when redistributing. Data redistribution follows
the PhysioNet data-use rules.

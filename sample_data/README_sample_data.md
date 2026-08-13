# Sample data

This folder lets you run `Maincode_LiDAR_Elevation2026_3rd_3.m` end-to-end without the
full (unpublished) raw-data ingestion and PBL/cloud-detection pipeline.

It contains **one real RHI scan** (13 elevation angles, 532 nm and 1064 nm channels,
acquired 2025-07-15 17:18:33-17:26:01 KST at the Busan North Port site), processed
through a simplified version of the signal-correction and Klett-inversion steps, plus
synthetic placeholder ERA5 and ASOS records so the comparison section of the script
also runs.

**This is a demo/test dataset, not a scientific product.** The background subtraction
uses a tail-mean estimate rather than the exponential curve fit (`createFit.m`) used in
the actual processing pipeline, and the PBL detection result (`h_top_m`) is a plausible
placeholder rather than the output of the multi-parameter detection algorithm
(Section 2.4 of the manuscript). Use it to confirm the retrieval code runs and produces
sensible output shapes/plots -- not to reproduce published numbers.

## Contents

| File | Description |
|---|---|
| `generate_sample_data.m` | Run this once in MATLAB. It builds and saves `processed_results_sample.mat`, `DetectResult_sample.mat`, and `era5_sample.mat` into this folder. |
| `ASOS_sample.csv` | 3 hourly rows in the same column layout as the real ASOS export (UTF-8 encoded, unlike the real EUC-KR files). |
| `Maincode_LiDAR_Elevation2026_3rd_3_sample.m` | A pre-edited copy of `../Maincode_LiDAR_Elevation2026_3rd_3.m`, already pointed at the sample `.mat`/CSV files below. Run this one directly — don't edit the top-level main script. |

## How to run

1. In MATLAB, `cd` into this `sample_data` folder and run:
   ```matlab
   generate_sample_data
   ```
   This creates `processed_results_sample.mat`, `DetectResult_sample.mat`, and
   `era5_sample.mat` alongside it.

2. Run `Maincode_LiDAR_Elevation2026_3rd_3_sample.m` (still with this `sample_data`
   folder as the working directory, since it loads the `.mat`/CSV files by relative
   path). It already has the four changes needed to run against the sample set:

   - The two `load(...)` lines near the top point at `processed_results_sample.mat`
     and `DetectResult_sample.mat`, plus a third line loading `era5_sample.mat`
     (the original script does not load `era5_*` itself — it expects them already in
     the workspace from an earlier step).
   - `time`, loaded from `processed_results_sample.mat`, is already a MATLAB
     `datetime` array (constructed directly in `generate_sample_data.m`), so no
     conversion is needed. Same for `era5_time`.
   - The ASOS section reads `ASOS_sample.csv` with `Encoding = 'UTF-8'` instead of
     the real EUC-KR file.
   - The visualization section's case indices are set to `testnum_pbl = 1`,
     `testnum_cloud = 1` (the sample only has one scan; there's no cloud-type case,
     so this just re-plots the same PBL-type scan for both).

3. You should get:
   - The dynamic-reference vs. conventional Klett inversion comparison figures
     (Figure 1 and 2 in the script) for the single sample scan.
   - The hourly-synchronized scatter comparison against the synthetic ERA5/ASOS
     values (will show a single point per panel, since there is only one scan and
     three synthetic hours).

If you'd rather build your own copy from scratch instead of using the one provided,
apply the same four edits to a fresh copy of `../Maincode_LiDAR_Elevation2026_3rd_3.m`.

## Using your own data instead

Once you're satisfied the code runs, point the `load(...)` calls in
`Maincode_LiDAR_Elevation2026_3rd_3.m` back at your own `processed_results.mat` /
`DetectResult.mat` (produced by the upstream stage-1/stage-2 processing described in
the manuscript) and your own ERA5/ASOS extracts.

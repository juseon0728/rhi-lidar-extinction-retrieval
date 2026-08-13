# RHI Lidar Aerosol Extinction Retrieval

MATLAB code for the improved (dynamic-reference, split-profile) Klett inversion described in:

> Shin, J., Sim, J., Joo, S., Kim, D., Cayetano, M. G., Kim, I., Noh, Y.
> "Improving Aerosol Extinction Retrieval from RHI Scanning Lidar by Accounting for
> Boundary-Layer and Cloud Effects in a Coastal Port Area." *Atmospheric Research* (submitted).

This repository contains the core retrieval algorithm (Section 2.5 of the manuscript): the
dynamic-reference-distance Klett inversion with split-profile handling for PBL-type cases
and post-cloud artifact suppression for cloud-type cases, plus the accompanying comparison
with ERA5 and ASOS boundary-layer/cloud-base products (Section 3.1), and the molecular
(Rayleigh) extinction coefficient profile used as the far-range reference (Section 2.3).

## Files

| File | Description |
|---|---|
| `Maincode_LiDAR_Elevation2026_3rd_3.m` | Main script: dynamic-reference Klett inversion, aerosol extinction retrieval, PBL/cloud visualization, and hourly-synchronized comparison against ERA5 and ASOS. |
| `ECelevations.m` | Conventional (fixed-reference) Klett inversion for a single elevation angle. |
| `ECelevations_upper.m` | Klett inversion for the upper section of a split profile, referenced against the molecular extinction coefficient. |
| `find_reference_alpha.m` | Estimates the extinction coefficient at the reference distance via linear regression of log-range-corrected signal (Collis and Russell, 2005). |
| `molecular_extinction/` | Standalone module: computes the molecular (Rayleigh) extinction coefficient profile from an AWS/ASOS-corrected ISA-1976 atmosphere, with Monte Carlo uncertainty propagation. See `molecular_extinction/README.md` for details. |

## Required inputs (not included)

This script assumes the following variables/files have already been produced by the
upstream processing pipeline (raw `.asc` file ingestion and multi-parameter PBL/cloud
detection, described in Sections 2.1–2.4 of the manuscript):

- `processed_results.mat` — contains `RCSCellA/B`, `MovmeanCellA/B`, `Distance`, `eleAngle`,
  `res`, `obs_alt_m`, `numSets`, `time`, and the conventional (fixed-reference) retrieval
  `ExtCoeff1064`/`ExtCoeff532` used for the before/after comparison plots.
- `DetectResult.mat` — struct array with fields `type` ('PBL' or 'Cloud'), `h_top_m`,
  `cloud2_h_m`, and `r_ref_m`, produced by the multi-parameter detection algorithm
  (Section 2.4).
- `era5_blh`, `era5_cbh`, `era5_time` — ERA5 boundary-layer-height and cloud-base-height
  time series (loaded into the workspace prior to running the comparison section).
- An ASOS surface observation CSV (temperature, pressure, RH, cloud cover, cloud base,
  visibility, wind speed/direction).

**Before running:** update the hardcoded local file paths in
`Maincode_LiDAR_Elevation2026_3rd_3.m` (`load(...)` calls near the top and the
`detectImportOptions`/`readtable` calls in the ASOS section) to point to your own copies
of these files.

## Try it with sample data

`sample_data/` contains a single real RHI scan plus a generator script that builds
minimal, correctly-structured `processed_results_sample.mat`, `DetectResult_sample.mat`,
and `era5_sample.mat` files -- enough to run the retrieval end-to-end without the
upstream (unpublished) processing pipeline. See `sample_data/README_sample_data.md`
for step-by-step instructions. This is for confirming the code runs, not for
reproducing the manuscript's results.

**Important:** `Maincode_LiDAR_Elevation2026_3rd_3.m` in this top-level folder still
points at the original hardcoded data paths and will NOT read `sample_data/` as-is.
To test with the sample dataset, run the pre-edited copy,
`sample_data/Maincode_LiDAR_Elevation2026_3rd_3_sample.m` (after generating the sample
`.mat` files) — it has the `load(...)` paths, ASOS file/encoding, and case indices
already updated to match `sample_data/`. Don't edit the top-level main script directly
for this; keep it pointed at your own real data.

## Method summary

- Molecular (Rayleigh) extinction is computed from an ISA-1976 atmosphere profile
  constrained by surface meteorological observations (Section 2.3).
- For PBL-type profiles, the reference distance is set dynamically 300 m below the
  detected PBL top; profiles that extend above the PBL top are split into a lower section
  (dynamic reference) and an upper section (fixed far-range molecular reference at 9.5 km),
  joined with a smoothed transition.
- For cloud-type profiles, the conventional fixed-reference inversion is retained but
  extinction values beyond the cloud layer are removed to suppress attenuation artifacts.
- A common (geometric-mean) scale factor is applied to both wavelengths at the section
  boundary to preserve Ångström-exponent continuity across the join.

## Requirements

- MATLAB (developed/tested with a recent release; uses `scatteredInterpolant`, `timetable`,
  `synchronize`, and `splitapply`, which require MATLAB R2016b or later).

## Notes on this release

- `find_reference_alpha.m` originally contained a minor internal function-name typo
  (`find_reference_alpa`) and corrupted (non-UTF-8) comment text; both have been
  corrected here without changing the numerical logic.
- `molecular_extinction/` is a separate, self-contained module (its own required inputs
  and instructions are documented in `molecular_extinction/README.md`) — it is not called
  by `Maincode_LiDAR_Elevation2026_3rd_3.m` directly; its output (the molecular extinction
  profile) is used as an input to the far-range reference in the split-profile Klett
  inversion (Section 2.3 of the manuscript).

## License

Add a license (e.g., MIT) here before making the repository public, if desired.

## Citation

If you use this code, please cite the manuscript above (full citation to be updated upon
publication) and archive a versioned release via Zenodo for a permanent DOI if possible.

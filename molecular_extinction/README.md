# Molecular (Rayleigh) extinction coefficient profile

Computes the molecular extinction coefficient profile α_mol(z) at 532 nm and 1064 nm used
as the far-range reference for the split-profile Klett inversion (Section 2.3 of the
manuscript), from an ISA-1976 standard atmosphere corrected with surface meteorological
observations (AWS/ASOS), and propagates uncertainty via Monte Carlo simulation across
three pressure-measurement-uncertainty scenarios.

## Files

| File | Description |
|---|---|
| `Rayleigh20260602Final.m` | Main script. Loads the RHI scan grid and ASOS data, builds the AWS/ASOS-corrected ISA profile, computes α_mol at both wavelengths, runs the Monte Carlo uncertainty analysis, exports results to Excel, and generates the manuscript figures (molecular extinction contour plot, meteorological-correction comparison, Monte Carlo uncertainty). |
| `load_asos_data.m` | Reads and QC-filters the ASOS CSV (temperature, pressure columns), returning a struct with per-record and mean values. |
| `define_physical_constants.m` | Returns a struct of physical constants (g, R, M, k_B, T0, P0, lapse rate L). |
| `load_isa_model.m` | Builds the ISA-1976 standard temperature/pressure profile from 0-2000 m. |
| `interpolate_isa_profile_with_aws.m` | Corrects the ISA profile using the AWS/ASOS surface temperature and pressure offsets. |
| `get_standard_rayleigh_cross_section.m` | Rayleigh scattering cross-section (Bucholtz, 1995) with King correction factor, for a given wavelength. |
| `perform_monte_carlo_simulation.m` | Monte Carlo trial loop propagating temperature/pressure measurement uncertainty into extinction-coefficient uncertainty. |
| `export_results_to_excel.m` | Writes the ISA profiles, extinction results, Monte Carlo results, and metadata to a multi-sheet Excel workbook. |

## Required inputs (not included)

- `Grid20260602.xlsx` — RHI scan geometry grid with columns `Angle`, `X` (horizontal
  distance, m), `Z` (altitude, m a.s.l.), used to map the 1-D extinction profile onto the
  2-D scan geometry for the contour plot.
- An ASOS surface observation CSV in the same column layout as
  `../sample_data/ASOS_sample.csv` (station, station name, datetime, temperature + QC
  flag, ..., local pressure + QC flag, ...). **Note:** this module reads local pressure
  from a fixed column position, and the file path/column layout in the script
  (`ASOS_Busan_Final_Juseon수정.csv`) is a specific variant of the ASOS export — it is not
  necessarily the same file used by the main retrieval script's ASOS section.

**Before running:** update the hardcoded paths at the top of `Rayleigh20260602Final.m`
(`grid_file`, `asos_file`) to point to your own copies, and adjust `station_height` (m
a.s.l.) to your observation site's station elevation.

## Method summary

- Surface temperature/pressure from ASOS are used to offset-correct an ISA-1976 standard
  atmosphere profile (`interpolate_isa_profile_with_aws.m`), rather than assuming standard
  conditions throughout.
- Molecular number density N(z) = P(z) / (k_B · T(z)) combined with the Rayleigh
  scattering cross-section (Bucholtz, 1995, with King correction factor F_k = 1.049 at
  532 nm, 1.047 at 1064 nm) gives α_mol(z) = N(z) · σ_Rayleigh.
- Uncertainty is propagated via Monte Carlo (50,000 trials) under three pressure-sensor
  uncertainty scenarios (±50, ±100, ±300 Pa) with a fixed temperature uncertainty of
  ±0.3 K, reported as relative uncertainty and 95% CI half-width vs. altitude.

## Requirements

- MATLAB (uses `readtable`, `scatteredInterpolant`, `exportgraphics`; developed/tested
  with a recent release).

## Notes on this release

- `get_standard_rayleigh_cross_section.m` computes the King correction factor F_k via an
  `if`/`elseif` on wavelength (532 nm or 1064 nm) with no `else` branch. It is only ever
  called with these two wavelengths in this pipeline, but if you extend this code to other
  wavelengths, add a fallback/error case rather than letting F_k go undefined.
- Copied verbatim from the original analysis folder; no corrections were needed for these
  files (unlike `find_reference_alpha.m` in the main retrieval module).

## License

See the top-level `LICENSE` (or add one before making the repository public).

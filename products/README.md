# Data products

Products of the published analysis (ancillary response applied at photon energy, detector-temperature-binned calibration, 8–17 keV particle proxy band, instrumental amplitude fixed to 0 on the dayside). All ratios are elemental weight ratios (oxide-closure model, Si reference). `products/` has the same layout as `outputs/`, where the pipeline writes them.

Products of an earlier version of the analysis (`*_v3*`) are in release v2.0.3 (Zenodo concept DOI 10.5281/zenodo.21993207, which resolves to the latest version).

| Path | Content |
|---|---|
| `maps/mapping_set.parquet` | 638,117 quality-0 CLASS footprints of the primary mapping set (24 monthly archives). Columns: `source_file` (L1 FITS name), `month`, `clat`/`clon` (footprint centre, deg), `solarang` (deg), `goes_T_mk` (GOES isothermal temperature, MK), `goes_xrsb` (W m⁻²), `n_counts_fit` (counts in 1.15–7.5 keV), `r_Mg`, `r_Al` (Mg/Si, Al/Si) and `sd_r_Mg`, `sd_r_Al` (1σ Fisher uncertainties). |
| `maps/mapping_set_epochB.parquet` | Quality-0 footprints of the second epoch (February 2022 – December 2023). The first epoch (November 2024 – May 2026) is the subset of the primary set with those months; `class_xrf/reproduce_release.py` derives it. |
| `maps/maps_2deg*.npz` | 2° equal-angle maps (90 × 180, row 0 = −90° lat, column 0 = −180° lon): `{Mg,Al}_mean` (weighted mean with footprint sharing), `_se` (formal standard error, √(Σf²w)/Σfw), `_wstd`, `_n` (effective footprint count Σf), `hit_all` / `hit_used`. Tags: `` primary; `_epochA`, `_epochB` epochs; `_b3` GOES ≥ B3; `_min1000`, `_min3000` count thresholds. No smoothing or infill. |
| `maps/summary_2deg*.json` | Pipeline stage counts and coverage statistics for each map set. |
| `validation/` | Landing-site (`sites_*`) and Lunar Prospector GRS (`grs_*`) comparisons, claim-rule outcomes (`claims_*`), split-half reliabilities (`score_diagnostics.json`), Chang'E and Chandrayaan-3 sites (`new_sites.csv`), weighted-median check (`weighted_median.json`); `*_v3fix*` are results of an earlier γ ≡ 0 run used as the reference for the free-γ model. |
| `epochs/epoch_compare.json` | Epoch comparison (2°, 6° and 10° blocks). |
| `xsm/` | XSM comparison used in the paper (XSMDAS 2.0, calibration database of 6 November 2026, fits in 1.3–10 keV): XSM 1T/2T fits per minute (`xsm_fits_*`), CLASS refits with GOES, XSM 1T and XSM 2T spectra (`class_refits_*`), monthly summaries. |
| `xsm_from_1p5keV/`, `xsm_calibration_2025/` | Same files for the sensitivity runs of Table 7: current calibration with fits in 1.5–10 keV, and calibration of 11 November 2025 with fits in 1.5–10 keV. |
| `months/<month>/` | Per-month calibration (`calib.json`: gain, offset, line width per detector-temperature bin), particle-background and instrumental templates (`background.npy`, `instrumental.npy`) and the stacked spectra used for calibration (`stack.npz`). |
| `figures/fig_background.png` | Figure 1, archived as a figure because the input of its right panel was not retained. |
| `paper_numbers.json` | Every number quoted in the manuscript (source of `paper/numbers.tex`). |

Not included: the per-spectrum fit tables of all dayside spectra (`outputs/months/<month>/fits.parquet`, about 1.1 GB, including flagged fits), which are available from the authors on request.

To regenerate Tables 5 and 8 and Figures 1, 4, 7 and 9 of the paper from a clean checkout:

    python -m class_xrf.reproduce

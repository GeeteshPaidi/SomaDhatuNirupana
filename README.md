# Global Mg/Si and Al/Si maps of the Moon from Chandrayaan-2 CLASS

Processing chain, data products and manuscript source for:

> *Global lunar Mg/Si and Al/Si weight-ratio maps from Chandrayaan-2 CLASS using GOES-derived solar spectra* (submitted to Advances in Space Research; release v2.2.0)
> Paidi Geetesh Chandra, Smarak Kanjilal, Subarno Maji.

The chain fits every Chandrayaan-2 CLASS Level-1 X-ray fluorescence spectrum on its raw counts with a Poisson (Cash) likelihood. The forward model is a simplified fundamental-parameter model:

- Sherman primary fluorescence with matrix attenuation and incidence geometry;
- a scattered solar spectrum;
- an erf-binned Gaussian detector response, with gain, offset and width calibrated in flight per detector-temperature bin;
- the energy dependence of the distributed CLASS ancillary response (ARF);
- a particle-background template.

The incident solar spectrum is an isothermal CHIANTI spectrum at the GOES XRS temperature of each exposure. Only public data are used.

## Repository layout

```
class_xrf/                       Python package; run its scripts from this folder with python -m
  reproduce.py                   Tables 5 and 8 and Figures 1, 4, 7 and 9 from products/ only
  model/
    forward_model.py             Fluorescence and scattering model, CLASS effective area, detector response
    solar_spectrum.py            GOES XRS -> temperature and emission measure; CHIANTI spectrum table
    spectrum_fitter.py           Cash-statistic fit: uncertainties, goodness of fit, quality flags
  pipeline/
    fit_month.py                 One month: read spectra, background templates, calibration, fits
    fit_all_months.py            All months with the published configuration
    make_maps.py                 2-degree maps, quality layers, spectrum counts per stage
  validation/
    reference_data.py            Returned-soil compositions and landing-site coordinates
    compare_apollo_luna_grs.py   Nine Apollo and Luna sites, and Lunar Prospector GRS
    compare_new_sites.py         Chang'E-3, 5 and 6 and Chandrayaan-3
    compare_epochs.py            Repeatability between two observing epochs
    reliability.py               Split-half reliabilities and correlation ceilings
    weighted_median.py           Maps from a weighted median instead of a weighted mean
  checks/
    xsm_level2.sh                XSM Level-1 -> 1-minute spectra (needs XSMDAS)
    xsm_comparison.py            XSM fits, and CLASS refits with XSM spectra
    goes_1s_cadence.py           GOES 1 s against 1-minute data
    synthetic_recovery.py        Recovery of known compositions from synthetic spectra
    line_width_temperature.py    Line width against detector temperature
    header_survey.py             Survey of the Level-1 headers
  manuscript/
    make_numbers.py              Every number and table of the paper
    make_figures.py              Figures of the paper
    plot_fits.py                 Example fits
    plot_site_spectra.py         Example spectra at two locations
data/                            Reference soil compositions and LOLA topography; other inputs go here
products/                        Results: maps, footprints, calibrations, comparisons (see products/README.md)
paper/                           Manuscript source; numbers.tex and tables/ are generated
tests/                           Unit tests
```

## Input data (not redistributed)

| Data | Source | Local path |
|---|---|---|
| CLASS Level-1 spectra (monthly archives) | Indian Space Science Data Centre, https://data.issdc.gov.in | `data/raw/YYYY/MM/DD/*.fits` |
| CLASS calibration bundle (`class_arf_v1.arf`) | Indian Space Science Data Centre | `data/calib/` |
| XSM Level-1 daily archives (December 2024, June and December 2025) | Indian Space Science Data Centre | `data/xsm/ch2_xsm_YYYYMMDD_v1.zip` |
| XSM software (XSMDAS 2.0) and calibration database (6 November 2026) | https://www.prl.res.in/ch2xsm/ | database in `data/xsm_caldb/` |
| GOES XRS 1-min science data (GOES-16 2020–2025, GOES-18 2024–2026) | NOAA NCEI | `data/goes/sci_xrsf-l2-avg1m_g1?_yYYYY_v2-2-1.nc` |
| Lunar Prospector GRS elemental abundances | PDS Geosciences, LP-L-GRS-5-ELEM-ABUNDANCE-V1.0 | `data/grs/lpgrs_high1_elem_abundance_5deg.{tab,lbl}` |

## Installation

Python 3.12:

```bash
pip install -r requirements.txt
```

## Reproducing the results

From the archived products only (no Level-1 data needed):

```bash
python -m class_xrf.reproduce    # Tables 5 and 8, Figures 1, 4, 7 and 9
python -m pytest tests           # unit tests
```

Main steps from the Level-1 data:

```bash
# solar spectra, fits and maps
python -m class_xrf.model.solar_spectrum --table --goes
python -m class_xrf.pipeline.fit_all_months
python -m class_xrf.pipeline.make_maps --months 2020_12:2021_02,2022_03,2024_03,2024_11:2026_05
python -m class_xrf.pipeline.make_maps --tag _epochA --months 2024_11:2026_05
python -m class_xrf.pipeline.make_maps --tag _epochB --months 2022_02:2023_12

# validation
python -m class_xrf.validation.compare_apollo_luna_grs
python -m class_xrf.validation.compare_new_sites
python -m class_xrf.validation.compare_epochs

# XSM comparison (the first line needs Linux and XSMDAS; repeat the second for 2025/06 and 2025/12)
xsmdas=/path/to/xsmdas bash class_xrf/checks/xsm_level2.sh YYYYMMDD ...
python -m class_xrf.checks.xsm_comparison --month 2024/12

# numbers, tables, figures and paper
python -m class_xrf.manuscript.make_numbers
python -m class_xrf.manuscript.make_figures
python -m class_xrf.manuscript.make_figures results
cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

The sensitivity runs are options of the same scripts (`--help`). `make_numbers.py` keeps the archived value of any number whose input is missing, and lists those numbers.

Everything runs on CPU (NumPy/SciPy, multiprocessing).

## Citation

See [`CITATION.cff`](CITATION.cff). Zenodo: [10.5281/zenodo.21993207](https://doi.org/10.5281/zenodo.21993207) (concept DOI, resolves to the latest version).

## License

MIT — see [`LICENSE`](LICENSE).

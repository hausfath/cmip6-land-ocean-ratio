# CMIP6 land/ocean warming ratios compared with observations

Land has warmed about twice as fast as the ocean surface. This repository
computes the land/ocean warming ratio in 45 CMIP6 models (historical +
SSP2-4.5, one member per model) and compares it with the observed ratio from
the land and ocean temperature ensembles in
[hausfath/land_ocean_ensembles](https://github.com/hausfath/land_ocean_ensembles).

The observed ratio is land air temperature over sea surface temperature (SST).
Model ratios in the literature are often air temperature over both land and
ocean, which is a different quantity. Here the model ratio is computed both
ways, and with several treatments of sea-ice areas, so that models and
observations can be compared like for like.

**Status: pilot.** One member per model; the internal-variability check, drift
checks on outlying models and one remaining model (KIOST-ESM) are not done. See
[METHODS.md](METHODS.md) for the full method, validation and caveats.

## Results

![CMIP6 and observed land/ocean warming ratios](outputs/land_ocean_ratio_cmip6_vs_obs.png)

Across-model median, 5–95% range and min–max of the ratio, and the probability
that a model's ratio is below the observed one (90% interval from resampling
models):

| | Models, land air / SST (`tas`/`tos`) | Models, land air / marine air (`tas`/`tas`) | Observed, pooled | Pr(model < obs), `tas`/`tos` |
|---|---|---|---|---|
| Warming, 2016–2025 relative to 1850–1900 | 2.01 [1.79–2.26] (1.61–2.35) | 1.49 [1.32–1.72] | 2.06 [1.62–2.82] | 0.58 [0.54–0.62] |
| Linear trend, 1979–2025 | 2.16 [1.85–2.45] (1.62–3.04) | 1.66 [1.51–2.00] | 2.23 [1.91–2.68] | 0.61 [0.54–0.67] |

- With SST in the denominator, the pooled observed ratio lies a little above
  the model median and well inside the model spread.
- With marine air temperature in the denominator the model ratio is about 0.5
  lower. Comparing that with the observed ratio would wrongly suggest that
  models underestimate the land/ocean contrast.
- Where the observations fall within the model distribution depends on the SST
  product. Pr(model < obs) for HadSST4, DCENT, COBE-SST3 and ERSSTv6 is 0.30,
  0.25, 0.77 and 0.98 for the warming ratio, and 0.29, 0.55, 0.68 and 0.89 for
  the 1979–2025 trend ratio. ERSSTv6 gives a ratio above nearly all models.

### Sea-ice treatment

![Sensitivity to the treatment of sea-ice areas](outputs/land_ocean_ratio_cmip6_vs_obs_seaice.png)

SST products differ in how they treat ice-covered ocean, and the model ratio
moves by 0.1 to 0.3 depending on which treatment is copied. The black markers
place each product's observed ratio against the model row closest to its
treatment; this matching is approximate.

| Model ocean (land warming the same in every row) | Models | Warming ratio, median | Trend ratio, median |
|---|---|---|---|
| SST, all ocean (under-ice water near freezing) | 45 | 2.01 | 2.16 |
| SST, open water only (boxes with more than 15% ice dropped) | 34 | 1.91 | 2.06 |
| SST, with air temperature over sea ice | 34 | 1.71 | 1.89 |
| SST, 60°S–60°N only | 45 | 1.91 | 2.08 |
| Marine air temperature, all ocean | 45 | 1.49 | 1.66 |

### Global air temperature versus blended global temperature

The same series give a rough estimate of how much faster global air
temperature (GSAT, global `tas`) warms than a blended land-air / SST mean
(GMST) in these models. GMST is built for each model as land fraction × land
`tas` plus ocean fraction × one of the ocean series below. Values are
across-model medians with 5–95% ranges; warming is relative to 1850–1900.

| Ocean term in blended GMST | Models | GSAT − GMST, 2016–2025 | Share of GSAT | GSAT − GMST, 1979–2025 trend | Share of GSAT |
|---|---|---|---|---|---|
| SST with air temperature over sea ice | 34 | 0.11 °C [0.05–0.16] | 8% [5–11] | 0.019 °C/decade [0.008–0.032] | 7% [4–11] |
| SST, open water only (boxes with more than 15% ice dropped) | 34 | 0.18 °C [0.09–0.26] | 13% [9–16] | 0.029 °C/decade [0.011–0.053] | 11% [6–15] |
| SST, 60°S–60°N only | 45 | 0.18 °C [0.08–0.25] | 14% [8–17] | 0.030 °C/decade [0.009–0.057] | 12% [5–17] |
| SST, all ocean (under-ice water near freezing) | 45 | 0.20 °C [0.11–0.28] | 15% [11–18] | 0.036 °C/decade [0.015–0.061] | 14% [9–17] |

For reference, the median model GSAT warming is 1.25 °C for 2016–2025 and
0.25 °C/decade for 1979–2025. The first row is the closest analogue of
infilled observational products; the all-ocean row is an upper bound that no
product uses. The reduced-domain rows weight the remaining ocean by the full
ocean fraction, no observational coverage masking is applied, and the two
ice-aware rows cover the 34 models with sea-ice concentration on the SST grid
(`scripts/gsat_gmst_blend.py`, details in METHODS.md). This is a property of
the models and does not establish the size or sign of the difference in the
real world.

### Check against published values

[Johnson & Rugenstein (2026)](https://arxiv.org/abs/2606.19581) report a mean
land-sea warming ratio of 1.78 (range 1.34 to 2.23) for 1979–2025 in 43 CMIP6
models between 70°S and 70°N. With the matching definition (air temperature
over both, land fraction above 0.5 counted as land) this analysis gives 1.85
(1.35 to 2.60). That misses the tolerance set in advance (mean within 0.05,
range ends within 0.15) on the mean and the upper end; the upper end is set by
single members of two models. Their analysis uses SSP5-8.5 after 2014 and a
different model set. Details in METHODS.md.

## Reproducing

Python 3.11 or later.

```bash
pip install -r requirements.txt
```

### Figures and comparison from the files in this repository

The per-model annual series (`outputs/model_series.csv`) and ratios
(`outputs/model_ratios.csv`) are committed, so the comparison and figures can be
regenerated without downloading any model output.

```bash
python scripts/fetch_obs.py            # observational ensembles, about 28 MB, pinned commit
python scripts/compare_obs.py          # model_summary.csv, model_vs_obs.csv, benchmark_JR.csv
python scripts/gsat_gmst_blend.py      # gsat_gmst_blend.csv
python scripts/plot_ratio_comparison.py
```

### Full pipeline from CMIP6 output

This streams monthly `tas`, `tos` and `siconc` for 45 models from the Pangeo
CMIP6 cloud archive (and ESGF for six models) and reduces each run to 5°
latitude-band sums and 5° × 5° box means. No gridded model fields are kept.
Expect roughly 10 to 35 minutes per model, limited by download speed, and about
2 GB of reduced files in `data/runs/`.

```bash
python scripts/build_pilot_manifest.py           # one member per model -> data/pilot_manifest.csv
python scripts/fetch_fx_esgf.py                  # land fraction and cell areas missing from Pangeo
python scripts/list_esgf.py                      # file listings for the ESGF-only models
python scripts/acquire_land_ocean.py --workers 5
python scripts/acquire_land_ocean.py --source esgf --workers 2
python scripts/compute_model_ratios.py           # model_series.csv, model_ratios.csv, validation.csv
```

`build_pilot_manifest.py` uses the archived catalogue rows in
`data/pangeo_catalog_subset.csv.gz`; pass the path to a fresh copy of
`pangeo-cmip6.csv` to rebuild them. The acquisition is resumable: finished runs
are skipped unless `--redo` is given.

## Contents

| Path | What it is |
|---|---|
| `METHODS.md` | Definitions, parameter choices, validation, results, caveats |
| `scripts/` | Pipeline, in the order shown above |
| `data/pilot_manifest.csv` | The run, stores and dataset versions used for each model |
| `data/qc_runs_cmip6.csv` | Joined historical + SSP2-4.5 runs that passed QC in a companion global-mean acquisition; the member choice starts from this list |
| `data/reference_global_tas.csv` | Independently computed annual global-mean `tas` for the same runs, used for validation |
| `data/runs_meta.csv`, `data/runs_meta_esgf.csv` | Per-run metadata and checks from the reduction |
| `data/fx/provenance.csv`, `data/esgf_listings.json.gz` | Sources, versions and checksums of files taken from ESGF |
| `data/model_institutions.csv` | Model to institution table for the institution-weighted sensitivity |
| `outputs/model_series.csv` | Annual series per model and definition (°C, absolute, or anomalies for the ice-aware ocean series) |
| `outputs/model_ratios.csv` | Land warming, ocean warming and their ratio per model, definition and metric |
| `outputs/model_vs_obs.csv` | Comparison with observations, pooled and by SST product |
| `outputs/validation.csv` | Per-run validation checks |

## Data sources and licences

- **CMIP6 model output**: WCRP Coupled Model Intercomparison Project Phase 6,
  read from the [Pangeo CMIP6 archive](https://pangeo-data.github.io/pangeo-cmip6-cloud/)
  on Google Cloud and from ESGF. Licensed by the modelling groups under
  Creative Commons licences (CC BY 4.0 for most models; some CC BY-SA 4.0 or
  CC BY-NC-SA 4.0), listed per model in the
  [CMIP6 controlled vocabularies](https://wcrp-cmip.github.io/CMIP6_CVs/).
  Dataset versions used are recorded in `data/pilot_manifest.csv`.
- **Observations**: the land surface air temperature and SST ensembles from
  [hausfath/land_ocean_ensembles](https://github.com/hausfath/land_ocean_ensembles),
  whose README describes the underlying datasets and their licences.
- **Code and derived tables in this repository**: MIT licence, see `LICENSE`.

# CMIP6 land/ocean warming ratio vs observations: methods

Status (2026-12-01): one-member-per-model pilot complete for 45 models; results
in `outputs/` and summarised under Results. Not yet done: KIOST-ESM, the
internal-variability check, the TCR-screened subset, drift checks on tail
models. The plan was reviewed by a statistics reviewer and a topic reviewer
before execution; their required changes are built into the design below.

Purpose: assess whether CMIP6 models reproduce the observed land/ocean warming
ratio when the model ratio is defined the same way as the observed one.

## Question

Is the observed ratio of land to ocean warming inside the range simulated by
CMIP6 historical + SSP2-4.5 runs, when the model ratio is defined the same way
as the observational one?

## Observational target

From the land and ocean temperature ensembles of
[hausfath/land_ocean_ensembles](https://github.com/hausfath/land_ocean_ensembles)
(`land_ocean_ratio_summary.csv`, `land_ocean_ratio_by_sst.csv` there; independent
pairing of the land air temperature and SST ensembles; 5–95%). The ensemble
files are fetched at a pinned commit by `scripts/fetch_obs.py`.
Model runs are compared with the paired-ratio distributions, not with the ratio
of medians (2.11).

| Paired ratio | All | HadSST4 | DCENT | COBE-SST3 | ERSSTv6 |
|---|---|---|---|---|---|
| Warming 2016–2025 vs 1850–1900 | 2.06 [1.62–2.82] | 1.88 | 1.83 | 2.18 | 2.59 |
| Trend 1979–2025 | 2.23 [1.91–2.68] | 2.04 | 2.18 | 2.27 | 2.49 |

The comparison is reported both against the pooled obs ratio, the single
headline estimate (about 2.1), and against each SST product,
because the spread across products is larger than the spread within any one of
them and the pooled result depends on the equal product weights.

## Model data

- Runs: joined CMIP6 historical + SSP2-4.5 runs that passed QC in a companion
  acquisition of global-mean `tas` from ESGF (409 runs, 48 models, primary
  variant family per model; listed in `data/qc_runs_cmip6.csv`).
- **Pilot: one member per model.** The lowest r-index among a model's QC-passed
  runs that has `tas` and `tos` for both experiments
  (`scripts/build_pilot_manifest.py` → `data/pilot_manifest.csv`).
  r1 for all but CESM2 (r4), EC-Earth3-Veg (r2), GISS-E2-1-G (r6, f2).
- Sources: Pangeo GCS zarr for 41 models (catalogue rows archived in
  `data/pangeo_catalog_subset.csv.gz`; tas versions equal those of the companion
  acquisition).
  ESGF for ACCESS-ESM1-5, CAS-ESM2-0, CanESM5-1, GISS-E2-1-H, GISS-E2-2-G,
  KIOST-ESM (`scripts/list_esgf.py` → `data/esgf_listings.json.gz`).
  EC-Earth3-HR has no `tos` on a reachable node and is excluded. IITM-ESM is
  excluded: its `tos` starts in 1900 and it publishes no ocean cell areas, cell
  vertices, land fraction or sea ice. KIOST-ESM is outstanding (its historical
  and SSP2-4.5 `tos` files are on different grids in the versions picked).
  45 models are analysed.
- Variables: `tas` (Amon), `tos` (Omon; native grid, except GFDL-CM4 `gr`),
  `siconc` (SImon, same grid as `tos`; missing for AWI-CM-1-1-MR, GISS-E2-1-G,
  GISS-E2-1-H, GISS-E2-2-G, KACE-1-0-G, MCM-UA-1-0; on a different grid from
  `tos` and not used for CMCC-CM2-SR5, CMCC-ESM2, NESM3, NorESM2-LM,
  NorESM2-MM), `sftlf`, `areacello`, `sftof`. The ice-aware ocean variants
  therefore cover 34 models.
- Fixed fields not on Pangeo come from ESGF, any experiment of the same model
  (`scripts/fetch_fx_esgf.py`, provenance in `data/fx/provenance.csv`).
- **Models with no published land fraction** (CIESM, FIO-ESM-2-0,
  KACE-1-0-G, MCM-UA-1-0, CAS-ESM2-0, KIOST-ESM): the EC-Earth3-HR land
  fraction (0.35°) conservatively averaged onto the model's atmosphere grid.
  Against three models with a real mask the proxy gives a global land fraction
  of 0.285 vs 0.292–0.294 and a mean absolute cell difference of 0.014–0.020.
  EC-Earth3-CC uses the EC-Earth3 mask (same grid). Flagged in `runs_meta`
  (`sftlf_src`); a proxy-mask-models-out sensitivity is reported.
- Period 1850–2030; SSP2-4.5 from 2015.

## Reduction (`scripts/acquire_land_ocean.py`)

One streaming pass per run; gridded model fields are never kept.

- Monthly sums in 5° latitude bands:
  - `tas` on the atmosphere grid with exact cell areas a and land fraction f,
    for five weights: a (all), a·f (land), a·(1−f) (ocean air), a where f ≥ 0.5,
    a where f ≥ 0.9.
  - `tos` on its native grid with w = areacello × sftof over valid cells:
    Σw·tos and Σw (the monthly Σw shows whether a model masks tos under ice).
  - With siconc s: Σw(1−s)·tos, Σw(1−s), Σw·s.
- Monthly 5°×5° box means (float32): land-weighted `tas`, ocean-weighted `tas`,
  `tos`, and ice-covered share of the box's ocean. These allow anomaly-based
  ice masking and observational coverage masking without another download.
- Hist and scenario spliced monthly; annual means from complete
  calendar years; months not weighted by length.
- areacello fallbacks: an `area` variable in the tos store; latitude bounds on
  regular grids; cell vertices otherwise. Never cos(lat) on a curvilinear grid.
- Checks on published fixed fields. `sftof` is used only if it is positive on
  at least 98% of the valid `tos` area (BCC-CSM2-MR's is misaligned with `tos`
  and is ignored). On regular grids a published `areacello` is used only if it
  agrees with areas from the latitude bounds to within 20% (MCM-UA-1-0's is low
  by a factor of about 160 and is ignored). Where `tos` is on the atmosphere
  grid and no `sftof` exists (the three GISS models), ocean weight is cell area
  × (1 − land fraction).

## Definitions (`scripts/compute_model_ratios.py`)

- **Headline: land `tas` / all-ocean `tos`**, land fraction-weighted.
- **Alternative: land `tas` / ocean `tas`.**
- Land domain. All land (incl. Antarctica, Greenland) and land north of 60°S are
  both reported. The obs land products have little or no Antarctic data before
  the late 1950s, and Antarctica (about 9% of land) warms slowly in models, so
  all-land lowers the model ratio relative to what the obs products measure.
- Coastal cells. Fraction weighting counts marine-influenced air as land, which
  lowers model land warming. Binary f ≥ 0.5 and f ≥ 0.9 land are reported.
- Ocean sea-ice conventions, matched to the SST products:
  - all-ocean `tos`, under-ice cells at the model's near-freezing value
    (COBE-SST3-like);
  - open-water SST: 5° box anomalies (1961–1990 monthly climatology), dropping
    box-months with more than 15% ice (HadSST4 / ERSSTv6-like). An absolute
    open-water mean is not used: its domain grows into cold water as ice
    retreats, which biases the warming low;
  - ice-filled: box SST anomaly blended with the box ocean-air `tas` anomaly by
    ice fraction (DCENT-like).
- Other variants: ocean 60°S–60°N with land unchanged; CRUTEM-style
  (2·NH + SH)/3 land; NH, SH and tropical (30°S–30°N) ratios.
- Metrics: warming, mean 2016–2025 (and 2011–2020) minus mean 1850–1900
  (1851–1900 for AWI-CM-1-1-MR); OLS trends 1950–2025, 1979–2025, 1981–2025,
  1991–2025, 1980–2014 (historical only).
- **Primary metrics** (fixed before seeing results; both reported): `tas_land/tos` for
  (i) warming 2016–2025 vs 1850–1900, the observational headline, and
  (ii) the 1979–2025 trend, where SST coverage is good and the obs ratio depends
  least on early-period bucket adjustments. Everything else is supporting.

## Model–obs comparison

- One ratio per model, equal weights. Median, 5–95% and min–max across models.
- Pr(model ratio < obs ratio) against the pooled paired-ratio distribution and
  against each SST product's, with a 90% interval from resampling models. A
  rank statistic, not a test.
- Land and ocean warming are also reported separately, with each SST product's
  obs point placed against the model land-vs-ocean relation, to separate "obs
  ocean is cool" from "obs land is warm given the ocean".
- Sensitivities: institution weighting; EC-Earth3 family out; proxy-mask models
  out. A TCR-screened subset (AR6 *likely* range 1.4–2.2 °C, from published
  TCR, not from each run's own warming) is pending a published TCR table.
- Not done: regression of the ratio on the same run's global warming (the two
  share noise with opposite sign).

## Internal variability (after the pilot)

One member per model is an unbiased draw for comparison with one observed
realization, but it adds noise, most for short trend windows. Planned check:
up to 3–5 members from every model that has them, pooled within-model variance
of the ratio by ANOVA. One member per model stays final only if perturbing each
model's value by the within-model σ moves Pr(model < obs) by less than about
half its model-resampling standard error and moves the 5/50/95 percentiles by
≤ 0.05. No statement about the models' forced ratio is made from single
members.

## Validation

1. Global `tas` from the band sums vs annual global means computed
   independently for the same run in the companion acquisition
   (`data/reference_global_tas.csv`; tolerance 1e-4 °C).
2. Land and ocean-air means recombine to the global mean (tolerance 1e-6 °C).
3. Ocean area within 3% of 3.61e14 m²; constant in time unless the model masks
   tos under ice (flagged); land fraction 0.28–0.30.
4. `tos` units, zero-filled land, coordinate sanity per run (`runs_meta`).
5. Box-anomaly global SST reproduces the band-sum SST anomaly.
6. Published benchmark: Johnson & Rugenstein (arXiv:2606.19581v2, verified
   against the paper 2026-12-01): "Models predict a robust warming of land
   relative to ocean, with a mean land-sea warming ratio of 1.78 between 70°
   north and south", "range from 1.34 to 2.23", 1979–2025, 43 CMIP6 models,
   land fraction > 0.5 counted as land. Our `JR_tas50_70S70N` definition
   follows this. Differences that prevent an exact match: they use SSP5-8.5
   after 2014 (we use SSP2-4.5), a different model set, a common 1° grid, and
   their member treatment is not stated. Pass criterion set in advance: mean
   within 0.05 and range ends within 0.15.

## Results (45 models, one member each; `outputs/`)

Validation: global `tas` matches the reference series to 4e-5 °C or better for
all 45 runs; the land/ocean-air identity holds to 2e-14 °C; box-anomaly SST
matches band-sum SST to 2e-8 °C; ocean areas are 3.52–3.65e14 m²; land fraction
is 0.285–0.300 except MIROC6 and MIROC-ES2L (0.306, from their own `sftlf`).

Benchmark against Johnson & Rugenstein (their 1.78, range 1.34–2.23): ours
1.85, range 1.35–2.60. This **fails** the pre-set criterion on the mean (by
0.065 against a 0.05 tolerance) and on the upper end. The lower end matches.
The upper end is set by CIESM (2.60) and NorESM2-LM (2.41), single members.
For 1980–2014, where the scenario does not enter, our mean is 1.90; they quote
1.90 for 1979–2014 for the subset of their models with AMIP runs. The paper
does not state the temperature variable used over the ocean; its Figure 1
caption and data statement name near-surface air temperature, and our
`tas`/`tas` definition reproduces its numbers far better than `tas`/`tos`.

Across-model ratio, median [5–95%] (min–max), and Pr(model < obs) with the 90%
model-resampling interval:

| | `tas_land/tos` | `tas_land/tas_ocean` | Pr vs pooled obs (`tas_land/tos`) |
|---|---|---|---|
| Warming 2016–2025 vs 1850–1900 | 2.01 [1.79–2.26] (1.61–2.35) | 1.49 [1.32–1.72] | 0.58 [0.54–0.62] |
| Trend 1979–2025 | 2.16 [1.85–2.45] (1.62–3.04) | 1.66 [1.51–2.00] | 0.61 [0.54–0.67] |

Pr(model < obs) for `tas_land/tos` by SST product (HadSST4, DCENT, COBE-SST3,
ERSSTv6): warming 0.30, 0.25, 0.77, 0.98; trend 0.29, 0.55, 0.68, 0.89.
Institution weighting, dropping the EC-Earth3 family and dropping the five
proxy-mask models each change these by 0.03 or less. Other definitions are in
`outputs/model_vs_obs.csv`; the ice-filled ocean variant (34 models) lowers the
model ratio most (warming median 1.73, trend 1.96).

Tail models needing a drift or run check before being cited individually:
CIESM (trend ratio 3.04), NorESM2-LM (2.65), CAMS-CSM1-0 (1.62 to 1.64 on both
metrics), GISS-E2-2-G (global warming of only 0.66 °C in 2016–2025).

## GSAT versus blended GMST (`scripts/gsat_gmst_blend.py`)

A rough estimate, from the same reduced series, of how much faster global `tas`
(GSAT) warms than a blended land-air / sea-surface mean (GMST) in these models.
GMST = f_land × land `tas` + (1 − f_land) × ocean series, with f_land each
model's global land fraction. Across-model median [5–95%] of GSAT − GMST:

| Ocean series | Models | 2016–2025 vs 1850–1900 | Share of GSAT | Trend 1979–2025 | Share of GSAT |
|---|---|---|---|---|---|
| SST with air temperature over sea ice | 34 | 0.11 °C [0.05–0.16] | 8% [5–11] | 0.02 °C/decade | 7% [4–11] |
| SST, open water only | 34 | 0.18 °C [0.09–0.26] | 13% [9–16] | 0.03 °C/decade | 11% [6–15] |
| SST, 60°S–60°N only | 45 | 0.18 °C [0.08–0.25] | 14% [8–17] | 0.03 °C/decade | 12% [5–17] |
| SST, all ocean | 45 | 0.20 °C [0.11–0.28] | 15% [11–18] | 0.04 °C/decade | 14% [9–17] |

The first row is the closest analogue of infilled observational products. The
reduced-domain rows weight the remaining ocean by the full ocean fraction. No
observational coverage masking is applied, the ice blending uses 5° box
anomalies (1961–1990), and this is a statement about the models only: whether
marine air warms faster than the sea surface in the real world is not
established by it.

## Caveats

- SSP2-4.5 forcing after 2014 is a scenario, not observed forcing.
- No piControl drift correction. A `tos` drift of 0.03 °C/century would change
  the 1850–1900-based ratio by about 0.1; models in either tail get a drift
  check before being cited.
- No observational coverage masking yet (possible from the saved box fields).
  Sparse 1850–1900 coverage affects the warming metric far more than trends
  since 1979.
- Pangeo `tos` versions are those in the 2022 catalogue; recorded per run, not
  checked against the latest ESGF version.
- The analysis can place the observed ratio within the model distribution per
  SST product. It cannot attribute a difference to model land physics, model
  SST patterns, or SST dataset error.

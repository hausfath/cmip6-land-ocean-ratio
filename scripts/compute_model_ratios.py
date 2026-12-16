"""
Land and ocean warming, and their ratio, for every reduced CMIP6 run in
data/runs/, under each land and ocean definition. See METHODS.md.

Outputs
  outputs/model_series.csv   annual series per run and definition (degC, absolute)
  outputs/model_ratios.csv   long table: run x definition pair x metric
  outputs/validation.csv     per-run checks (global mean vs reference series, identities, areas)

    python scripts/compute_model_ratios.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE / "data" / "runs"
OUT = HERE / "outputs"
REF = HERE / "data" / "reference_global_tas.csv"   # independent global-mean tas for the same runs
BASE = (1850, 1900)
WARMING = {"warming 2016-2025": (2016, 2025), "warming 2011-2020": (2011, 2020)}
TRENDS = {f"trend {a}-{b}": (a, b) for a, b in
          [(1950, 2025), (1979, 2025), (1981, 2025), (1991, 2025), (1980, 2014)]}
CLIM = (1961, 1990)          # reference period for box anomalies (ice-masked SST variants)
ICE_MAX = 0.15               # box-months with more ice than this are dropped (open-water variant)
LAT = np.arange(-87.5, 90, 5.0)                       # band centres
BOX_AREA = None

# (land definition, ocean definition) pairs reported
PAIRS = {
    "tas_land/tos": ("land", "tos"),                              # headline
    "tas_land/tas_ocean": ("land", "tas_ocean"),                  # tas/tas alternative
    "tas_land_noAnt/tos": ("land_noAnt", "tos"),                  # land north of 60S
    "tas_land_noAnt/tos_60S60N": ("land_noAnt", "tos_60"),        # masks decoupled
    "tas_land_noAnt/tos_open": ("land_noAnt", "tos_open"),        # HadSST4/ERSST-like ice handling
    "tas_land_noAnt/tos_icefill": ("land_noAnt", "tos_icefill"),  # DCENT-like: air temp over ice
    "tas_land50/tos": ("land50", "tos"),
    "tas_land90/tos": ("land90", "tos"),
    "tas_land_crutem/tos": ("land_crutem", "tos"),                # (2 NH + SH) / 3, north of 60S
    "tas_land/tos_NH": ("land_nh", "tos_nh"),
    "tas_land/tos_SH_noAnt": ("land_sh_noAnt", "tos_sh"),
    "tas_land/tos_tropics": ("land_tropics", "tos_tropics"),      # 30S-30N
    "JR_tas50_70S70N": ("jr_land", "jr_ocean"),                   # Johnson & Rugenstein definition
}


REFERENCE = pd.read_csv(REF) if REF.exists() else pd.DataFrame(
    columns=["model", "member", "year", "global_tas"])


def annual(x: np.ndarray, ny: int) -> np.ndarray:
    return x.reshape(ny, 12, *x.shape[1:]).mean(axis=1)


def band_mean(s, a, sel):
    """s (T, NB) sums, a (NB,) or (T, NB) weights -> (T,) mean over selected bands."""
    a = np.broadcast_to(a, s.shape)
    return s[:, sel].sum(axis=1) / a[:, sel].sum(axis=1)


def box_anomaly_mean(box, w, ym, keep=None):
    """Area-weighted mean of monthly box anomalies (vs CLIM monthly climatology),
    optionally over a time-varying subset of boxes. Returns a monthly series."""
    yrs, mon = ym[:, 0], ym[:, 1]
    inclim = (yrs >= CLIM[0]) & (yrs <= CLIM[1])
    anom = np.full(box.shape, np.nan)
    for m in range(1, 13):
        i = mon == m
        with np.errstate(invalid="ignore"):
            clim = np.nanmean(box[i & inclim], axis=0)
        anom[i] = box[i] - clim
    ok = np.isfinite(anom) & (w > 0)
    if keep is not None:
        ok &= keep
    ww = np.where(ok, w, 0.0)
    return (np.where(ok, anom, 0.0) * ww).sum(axis=(1, 2)) / ww.sum(axis=(1, 2))


def series_for_run(path: Path) -> tuple[pd.DataFrame, dict]:
    d = np.load(path)
    ym = d["ym"]
    nfull = (len(ym) // 12) * 12
    assert ym[0, 1] == 1, "series does not start in January"
    ym = ym[:nfull]
    years = ym[::12, 0]
    ny = len(years)
    ts, ta = d["tas_sum"][:, :nfull], d["tas_area"]
    k = {n: i for i, n in enumerate(d["tas_keys"])}
    allb = np.ones(36, bool)
    n60 = LAT > -60
    b60 = np.abs(LAT) < 60
    b70 = np.abs(LAT) < 70
    nh, sh = LAT > 0, LAT < 0
    trop = np.abs(LAT) < 30
    S = {}
    S["global_tas"] = band_mean(ts[k["all"]], ta[k["all"]], allb)
    S["land"] = band_mean(ts[k["land"]], ta[k["land"]], allb)
    S["tas_ocean"] = band_mean(ts[k["ocean"]], ta[k["ocean"]], allb)
    S["land_noAnt"] = band_mean(ts[k["land"]], ta[k["land"]], n60)
    S["land50"] = band_mean(ts[k["land50"]], ta[k["land50"]], allb)
    S["land90"] = band_mean(ts[k["land90"]], ta[k["land90"]], allb)
    S["land_nh"] = band_mean(ts[k["land"]], ta[k["land"]], nh)
    S["land_sh_noAnt"] = band_mean(ts[k["land"]], ta[k["land"]], sh & n60)
    S["land_crutem"] = (2 * S["land_nh"] + S["land_sh_noAnt"]) / 3
    S["land_tropics"] = band_mean(ts[k["land"]], ta[k["land"]], trop)
    S["jr_land"] = band_mean(ts[k["land50"]], ta[k["land50"]], b70)
    S["jr_ocean"] = band_mean(ts[k["all"]] - ts[k["land50"]], ta[k["all"]] - ta[k["land50"]], b70)
    os_, ow = d["tos_sum"][:nfull], d["tos_w"][:nfull]
    S["tos"] = band_mean(os_, ow, allb)
    S["tos_60"] = band_mean(os_, ow, b60)
    S["tos_nh"], S["tos_sh"] = band_mean(os_, ow, nh), band_mean(os_, ow, sh)
    S["tos_tropics"] = band_mean(os_, ow, trop)
    # ice-aware variants, anomaly-based on the 5-degree boxes
    bw = d["box_tos_w"]
    bt = d["box_tos"][:nfull].astype(float)
    ice = d["box_ice_frac"][:nfull].astype(float)
    has_ice = bool(np.isfinite(ice).any())
    S["tos_boxanom"] = box_anomaly_mean(bt, bw, ym)                 # check: ~ tos anomaly
    if has_ice:
        S["tos_open"] = box_anomaly_mean(bt, bw, ym, keep=np.nan_to_num(ice, nan=1.0) <= ICE_MAX)
        air = d["box_tas_ocean"][:nfull].astype(float)
        c = np.clip(np.nan_to_num(ice, nan=0.0), 0, 1)
        blend_ok = np.isfinite(air) & np.isfinite(bt)
        # anomalies of each field first, then blend by ice fraction (DCENT-like fill)
        def anom(x):
            out = np.full(x.shape, np.nan)
            inclim = (ym[:, 0] >= CLIM[0]) & (ym[:, 0] <= CLIM[1])
            for m in range(1, 13):
                i = ym[:, 1] == m
                with np.errstate(invalid="ignore"):
                    out[i] = x[i] - np.nanmean(x[i & inclim], axis=0)
            return out
        a_t, a_a = anom(bt), anom(air)
        blend = np.where(blend_ok, (1 - c) * a_t + c * a_a, a_t)
        ok = np.isfinite(blend) & (bw > 0)
        ww = np.where(ok, bw, 0.0)
        S["tos_icefill"] = (np.where(ok, blend, 0.0) * ww).sum(axis=(1, 2)) / ww.sum(axis=(1, 2))
    ann = pd.DataFrame({n: annual(v, ny) for n, v in S.items()}, index=pd.Index(years, name="year"))
    # ---- checks
    fl = ta[k["land"]].sum() / ta[k["all"]].sum()
    chk = dict(identity_err=float(np.abs(fl * ann["land"] + (1 - fl) * ann["tas_ocean"]
                                         - ann["global_tas"]).max()),
               land_frac=float(fl), ocean_area_1e14=float(ow[0].sum() / 1e14),
               ocean_area_range_pct=float(100 * np.ptp(ow.sum(axis=1)) / ow.sum(axis=1).mean()),
               has_ice=has_ice, first_year=int(years[0]), last_year=int(years[-1]),
               tos_1850_1900=float(ann["tos"].loc[:1900].mean()),
               tas_ocean_1850_1900=float(ann["tas_ocean"].loc[:1900].mean()))
    model, member = path.stem.split("__")
    r = REFERENCE[(REFERENCE.model == model) & (REFERENCE.member == member)].set_index("year").global_tas
    if len(r):
        chk["ref_max_abs_diff"] = float((ann["global_tas"] - r).abs().max())
    a0 = ann["tos"] - ann["tos"].loc[CLIM[0]:CLIM[1]].mean()
    chk["boxanom_vs_tos_max_diff"] = float((ann["tos_boxanom"] - a0).abs().max())
    return ann, chk


def metric(s: pd.Series, name: str) -> float:
    if name in WARMING:
        a, b = WARMING[name]
        base = s.loc[max(BASE[0], s.index[0]):BASE[1]]
        return float(s.loc[a:b].mean() - base.mean())
    a, b = TRENDS[name]
    x = s.loc[a:b]
    if len(x) != b - a + 1:
        return np.nan
    return float(np.polyfit(x.index, x.values, 1)[0] * 10)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    rows, checks, series = [], [], []
    for path in sorted(RUNS.glob("*.npz")):
        model, member = path.stem.split("__")
        ann, chk = series_for_run(path)
        checks.append(dict(model=model, member=member, **chk))
        series.append(ann.assign(model=model, member=member).reset_index())
        for mname in list(WARMING) + list(TRENDS):
            g = metric(ann["global_tas"], mname)
            for pair, (ln, on) in PAIRS.items():
                if ln not in ann or on not in ann:
                    continue
                L, O = metric(ann[ln], mname), metric(ann[on], mname)
                rows.append(dict(model=model, member=member, definition=pair, metric=mname,
                                 land=L, ocean=O, ratio=L / O, diff=L - O, global_tas=g))
    pd.concat(series).to_csv(OUT / "model_series.csv", index=False, float_format="%.5f")
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "model_ratios.csv", index=False, float_format="%.5f")
    chk = pd.DataFrame(checks)
    chk.to_csv(OUT / "validation.csv", index=False, float_format="%.6g")
    print(f"{chk.shape[0]} runs")
    print(chk.drop(columns=["member"]).to_string(index=False))
    piv = res[res.metric.isin(["warming 2016-2025", "trend 1979-2025", "trend 1980-2014"])] \
        .groupby(["metric", "definition"]).ratio.describe(percentiles=[0.05, 0.5, 0.95])
    print(piv[["count", "5%", "50%", "95%", "min", "max"]].round(2).to_string())


if __name__ == "__main__":
    main()

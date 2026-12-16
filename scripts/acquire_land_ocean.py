"""
Stream CMIP6 tas, tos and siconc for the runs in data/pilot_manifest.csv and
reduce each run to (i) monthly sums in 5-degree latitude bands and (ii) monthly
5x5-degree box means. Gridded model fields are never kept.

Per run -> data/runs/<model>__<member>.npz
  ym              (T, 2)       year, month of the joined historical + ssp245 series
  band_edges      (37,)
  Atmosphere grid (a = cell area, f = land fraction from sftlf):
  tas_sum         (5, T, 36)   sum(w_k * tas) [m2 degC], k = TAS_KEYS:
                               all (a), land (a f), ocean (a (1-f)),
                               land50 (a where f >= 0.5), land90 (a where f >= 0.9)
  tas_area        (5, 36)      sum(w_k) [m2]
  box_tas_land    (T, 36, 72)  float32 box mean of tas weighted by a f   [degC]
  box_tas_ocean   (T, 36, 72)  float32 box mean of tas weighted by a (1-f)
  box_area_land, box_area_ocean (36, 72) [m2]
  Ocean grid (w = areacello * sftof on cells with valid tos, s = siconc fraction):
  tos_sum, tos_w            (T, 36)  sum(w tos), sum(w)            all-ocean SST
  tos_open_sum, tos_open_w  (T, 36)  sum(w (1-s) tos), sum(w (1-s)) open-water SST
  ice_w                     (T, 36)  sum(w s)                       ice-covered area
  box_tos         (T, 36, 72)  float32 box mean of tos [degC] (NaN where no ocean)
  box_tos_w       (36, 72)     box ocean weight, first month [m2]
  box_ice_frac    (T, 36, 72)  float32 ice-covered share of the box's ocean area
                               (for anomaly-based ice masking; the open-water band
                               sums are absolute means over a changing domain)
Run metadata (stores, versions, grid sizes, checks) -> data/runs_meta.csv.

Monthly values are not weighted by days in month.

Environment: requirements.txt (xarray, zarr<3, gcsfs, netCDF4).

    python scripts/acquire_land_ocean.py --only '^CanESM5$'
    python scripts/acquire_land_ocean.py --workers 5
    python scripts/acquire_land_ocean.py --source esgf --workers 2
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import threading
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
DATA = HERE / "data"
RUNS = DATA / "runs"
FX = DATA / "fx"                      # fixed fields fetched from ESGF (fetch_fx_esgf.py)
END_YEAR = 2030
R_EARTH = 6.371e6
EDGES = np.arange(-90.0, 90.1, 5.0)
NB, NL = 36, 72
TAS_KEYS = ["all", "land", "ocean", "land50", "land90"]
LOCK = threading.Lock()
NC_LOCK = threading.Lock()


def log(msg: str) -> None:
    with LOCK:
        print(msg, flush=True)


# ------------------------------------------------------------ helpers -------
ESGF_NODES = ["esgf-node.ornl.gov", "eagle.alcf.anl.gov", "esgdata.gfdl.noaa.gov",
              "esgf-data.ucar.edu", "crd-esgf-drc.ec.gc.ca", "dpesgf03.nccs.nasa.gov",
              "esgf.ceda.ac.uk", "esgf.nci.org.au", "esg-dn1.nsc.liu.se", "esgf3.dkrz.de",
              "esgf-data04.diasjp.net"]
_listings: dict | None = None


def esgf_candidates(key: str) -> list[dict]:
    """Datasets for 'model|member|experiment|variable' from data/esgf_listings.json.gz,
    newest version first, then node preference."""
    global _listings
    import gzip, json
    with LOCK:
        if _listings is None:
            _listings = json.load(gzip.open(DATA / "esgf_listings.json.gz", "rt"))
    c = [d for d in _listings.get(key, []) if d["node"] in ESGF_NODES
         and all(f["url"] for f in d["files"])]
    return sorted(c, key=lambda d: (-int(d["version"]), ESGF_NODES.index(d["node"])))


def esgf_download(key: str, tmp: Path) -> tuple[list[Path], dict]:
    """Download the files of the newest reachable dataset that overlap 1850-END_YEAR
    (checksum-verified) into tmp. Raw files are deleted by the caller after reduction."""
    import hashlib, re, requests
    err = "no dataset listed"
    for d in esgf_candidates(key):
        paths = []
        try:
            for f in sorted(d["files"], key=lambda f: f["title"]):
                m = re.search(r"_(\d{4})\d{0,4}-(\d{4})\d{0,4}\.nc", f["title"])
                if m and int(m.group(1)) > END_YEAR:
                    continue
                dst = tmp / f["title"]
                h = hashlib.new((f["checksum_type"] or "SHA256").lower().replace("-", ""))
                with requests.get(f["url"], stream=True, timeout=(60, 300),
                                  headers={"User-Agent": "cmip6-land-ocean-ratio/0.1"}) as r:
                    r.raise_for_status()
                    with open(dst, "wb") as out:
                        for chunk in r.iter_content(1 << 20):
                            out.write(chunk); h.update(chunk)
                if f["checksum"] and h.hexdigest() != f["checksum"]:
                    raise RuntimeError(f"checksum mismatch {f['title']}")
                paths.append(dst)
            return paths, d
        except Exception as e:
            err = f"{d['node']}: {type(e).__name__}: {str(e)[:100]}"
            log(f"    {key} v{d['version']} {err}")
            for q in paths:
                q.unlink(missing_ok=True)
    raise RuntimeError(f"ESGF download failed for {key} ({err})")


def open_store(zstore: str):
    import xarray as xr
    if zstore.startswith("esgf:"):
        key = zstore[5:]
        tmp = DATA / "tmp" / key.replace("|", "__")
        tmp.mkdir(parents=True, exist_ok=True)
        paths, d = esgf_download(key, tmp)
        with NC_LOCK:
            parts = [xr.open_dataset(q, decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
                     for q in paths]
            ds = xr.concat(parts, "time", data_vars="minimal", coords="minimal",
                           compat="override") if len(parts) > 1 else parts[0]
        ds.attrs["_esgf_dataset"] = d["dataset_id"]
        return ds
    return xr.open_zarr(zstore, consolidated=True,
                        decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
                        storage_options={"token": "anon"})


def open_fixed(model: str, var: str, zstore):
    """Fixed field from the Pangeo store, or from data/fx/<model>_<var>.nc."""
    import xarray as xr
    local = FX / f"{model}_{var}.nc"
    if local.exists():
        with NC_LOCK:
            return xr.open_dataset(local).load(), f"esgf:{local.name}"
    if isinstance(zstore, str) and zstore:
        return xr.open_zarr(zstore, consolidated=True,
                            storage_options={"token": "anon"}).load(), zstore
    return None, ""


def clean_time(ds):
    t = ds.indexes["time"]
    if not t.is_monotonic_increasing or t.has_duplicates:
        _, first = np.unique(np.asarray(t), return_index=True)
        ds = ds.isel(time=np.sort(first)).sortby("time")
    return ds.sel(time=slice(None, str(END_YEAR)))


def ym_of(ds) -> np.ndarray:
    return np.array([[x.year, x.month] for x in ds.indexes["time"]], dtype=int)


def band_index(lat: np.ndarray) -> np.ndarray:
    return np.clip(np.floor((lat + 90.0) / 5.0).astype(int), 0, NB - 1)


def lon_index(lon: np.ndarray) -> np.ndarray:
    return np.clip(np.floor(np.mod(lon, 360.0) / 5.0).astype(int), 0, NL - 1)


# ----------------------------------------------------------------- tas ------
def regular_areas(ds, var: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cell areas (lat, lon) in m2 for a regular lat-lon grid from lat bounds
    (cos(lat) without bounds), plus latitude and longitude centres."""
    da = ds[var]
    if "lat" not in da.dims or "lon" not in da.dims:
        raise RuntimeError(f"{var}: not a regular lat-lon grid {da.dims}")
    lat = np.asarray(ds["lat"].values, dtype=float)
    lon = np.asarray(ds["lon"].values, dtype=float)
    bname = ds["lat"].attrs.get("bounds", "lat_bnds")
    if bname in ds:
        b = np.asarray(ds[bname].values, dtype=float)
        if b.ndim == 3:
            b = b[0]
        b = np.clip(b, -90, 90)
        dsin = np.abs(np.sin(np.deg2rad(b[:, 1])) - np.sin(np.deg2rad(b[:, 0])))
    else:
        dsin = np.cos(np.deg2rad(lat))
    dsin = dsin / dsin.sum() * 2.0          # exact sphere total even if bounds are imperfect
    a = R_EARTH ** 2 * dsin[:, None] * (2 * np.pi / len(lon)) * np.ones((1, len(lon)))
    return a, lat, lon


def std_names(ds):
    ren = {k: v for k, v in (("latitude", "lat"), ("longitude", "lon")) if k in ds.dims}
    return ds.rename(ren) if ren else ds


# Models that publish no sftlf anywhere (Pangeo or ESGF, checked 2026-12-01).
# EC-Earth3-CC shares the EC-Earth3 atmosphere grid and land mask. The others get a
# proxy: the EC-Earth3-HR land fraction (0.35 deg) conservatively averaged onto the
# model's atmosphere grid. Proxy-mask models are flagged in runs_meta (sftlf_src).
SFTLF_SIBLING = {"EC-Earth3-CC": "EC-Earth3"}
PROXY_SRC = "EC-Earth3-HR"


def sibling_store(model: str) -> str:
    m = pd.read_csv(DATA / "pilot_manifest.csv").fillna("").set_index("model")
    return m.loc[model, "sftlf"]


def _edges(c: np.ndarray, lo: float | None, hi: float | None) -> np.ndarray:
    mid = (c[1:] + c[:-1]) / 2
    first = c[0] - (mid[0] - c[0]) if lo is None else lo
    last = c[-1] + (c[-1] - mid[-1]) if hi is None else hi
    return np.concatenate([[first], mid, [last]])


def _overlap(src_e: np.ndarray, tgt_e: np.ndarray) -> np.ndarray:
    """(n_tgt, n_src) overlap lengths of ascending 1-D intervals."""
    lo = np.maximum(tgt_e[:-1, None], src_e[None, :-1])
    hi = np.minimum(tgt_e[1:, None], src_e[None, 1:])
    return np.clip(hi - lo, 0, None)


def proxy_land_fraction(lat: np.ndarray, nlon: int, lon: np.ndarray) -> tuple[np.ndarray, str]:
    import xarray as xr
    with NC_LOCK:
        ref = xr.open_dataset(FX / f"{PROXY_SRC}_sftlf.nc").load()
    rlat = np.asarray(ref["lat"].values, float); rlon = np.asarray(ref["lon"].values, float)
    rf = np.nan_to_num(np.asarray(ref["sftlf"].values, float)) / 100.0
    if rlat[0] > rlat[-1]:
        rlat, rf = rlat[::-1], rf[::-1]
    flip = lat[0] > lat[-1]
    tl = lat[::-1] if flip else lat
    Wy = _overlap(np.sin(np.deg2rad(_edges(rlat, -90, 90))), np.sin(np.deg2rad(_edges(tl, -90, 90))))
    re_, te = _edges(rlon, None, None), _edges(lon, None, None)
    Wx = sum(_overlap(re_ + k, te) for k in (-360.0, 0.0, 360.0))
    f = (Wy @ rf @ Wx.T) / (Wy.sum(1)[:, None] * Wx.sum(1)[None, :])
    if flip:
        f = f[::-1]
    return np.clip(f, 0.0, 1.0), f"proxy: {PROXY_SRC} sftlf regridded"


def land_fraction(model: str, zstore, lat: np.ndarray, nlon: int, lon: np.ndarray) -> tuple[np.ndarray, str]:
    fx, src = open_fixed(model, "sftlf", zstore)
    if fx is None and model in SFTLF_SIBLING:
        fx, src = open_fixed(SFTLF_SIBLING[model], "sftlf", sibling_store(SFTLF_SIBLING[model]))
        src = f"sibling {SFTLF_SIBLING[model]}: {src}"
    if fx is None:
        return proxy_land_fraction(lat, nlon, lon)
    fx = std_names(fx)
    f = fx["sftlf"].squeeze(drop=True).transpose("lat", "lon")
    flat = np.asarray(fx["lat"].values, dtype=float)
    if f.shape != (len(lat), nlon):
        raise RuntimeError(f"sftlf shape {f.shape} != tas grid {(len(lat), nlon)}")
    v = np.asarray(f.values, dtype=float)
    if np.allclose(flat, lat[::-1], atol=1e-2) and not np.allclose(flat, lat, atol=1e-2):
        v = v[::-1]
    elif not np.allclose(flat, lat, atol=1e-2):
        raise RuntimeError("sftlf latitudes differ from tas latitudes")
    v = np.nan_to_num(v, nan=0.0)
    v[(v < 0) | (v > 1e3)] = 0.0
    if v.max() > 1.5:
        v = v / 100.0
    return np.clip(v, 0.0, 1.0), src


def reduce_tas(zstore: str, f, model: str, sftlf_store):
    ds = std_names(clean_time(open_store(zstore)))
    a, lat, lon = regular_areas(ds, "tas")
    src = ""
    if f is None:
        f, src = land_fraction(model, sftlf_store, lat, len(lon), lon)
    ATM_GRID[model] = (lat, lon, f)
    da = ds["tas"].squeeze(drop=True).transpose("time", "lat", "lon")
    BL = np.zeros((NB, len(lat))); BL[band_index(lat), np.arange(len(lat))] = 1.0
    BO = np.zeros((NL, len(lon))); BO[lon_index(lon), np.arange(len(lon))] = 1.0
    w5 = np.stack([a, a * f, a * (1 - f), a * (f >= 0.5), a * (f >= 0.9)])
    box_area = np.einsum("by,kyx,lx->kbl", BL, w5[1:3], BO)          # (2, NB, NL)
    sums, boxes, unit = [], [], ""
    for i in range(0, da.sizes["time"], 480):
        x = np.asarray(da.isel(time=slice(i, i + 480)).values, dtype=np.float64)
        if not np.isfinite(x).all():
            raise RuntimeError("tas has non-finite values")
        unit = "K" if x.mean() > 100 else "degC"
        if unit == "K":
            x = x - 273.15
        sums.append(np.einsum("tyx,kyx->kty", x, w5) @ BL.T)        # (5, t, NB)
        bx = np.einsum("by,tkyx,lx->ktbl", BL, x[:, None] * w5[None, 1:3], BO, optimize=True)
        with np.errstate(invalid="ignore", divide="ignore"):
            boxes.append((bx / box_area[:, None]).astype(np.float32))
    areas = w5.sum(axis=2) @ BL.T
    info = dict(tas_shape=f"{len(lat)}x{len(lon)}", tas_units=unit, sftlf_src=src,
                land_frac=float(areas[1].sum() / areas[0].sum()),
                land50_frac=float(areas[3].sum() / areas[0].sum()))
    return ym_of(ds), np.concatenate(sums, axis=1), areas, np.concatenate(boxes, axis=1), box_area, info, f


# ----------------------------------------------------------------- tos ------
LAT_NAMES = ("lat", "latitude", "nav_lat", "geolat", "TLAT", "tlat", "ULAT")
LON_NAMES = ("lon", "longitude", "nav_lon", "geolon", "TLONG", "tlon", "ULONG")
VLAT = ("vertices_latitude", "lat_bnds", "bounds_nav_lat", "lat_vertices", "latitude_bnds")
VLON = ("vertices_longitude", "lon_bnds", "bounds_nav_lon", "lon_vertices", "longitude_bnds")


def vertex_areas(ds, shape) -> np.ndarray | None:
    """Cell areas from corner vertices (line-integral formula; adequate for cells
    that do not contain a pole). Used only when areacello is not published."""
    la = next((n for n in VLAT if n in ds.variables and ds[n].ndim >= 3), None)
    lo = next((n for n in VLON if n in ds.variables and ds[n].ndim >= 3), None)
    if la is None or lo is None:
        return None
    vla, vlo = ds[la], ds[lo]
    if "time" in vla.dims:
        vla, vlo = vla.isel(time=0), vlo.isel(time=0)
    phi = np.deg2rad(np.asarray(vla.values, dtype=float))
    lam = np.deg2rad(np.asarray(vlo.values, dtype=float))
    if phi.shape[:-1] != shape:
        return None
    s = np.zeros(shape)
    nv = phi.shape[-1]
    for k in range(nv):
        k2 = (k + 1) % nv
        dl = lam[..., k2] - lam[..., k]
        dl = (dl + np.pi) % (2 * np.pi) - np.pi
        s += dl * (2 + np.sin(phi[..., k]) + np.sin(phi[..., k2]))
    return np.abs(s) * R_EARTH ** 2 / 2.0


ATM_GRID: dict = {}      # model -> (lat, lon, land fraction) of the atmosphere grid


def ocean_grid(ds, model: str, areacello_store, sftof_store):
    """Per-cell weights (flattened over the spatial dims of tos), box index and info."""
    da = ds["tos"]
    sdims = [d for d in da.dims if d != "time"]
    shape = tuple(ds.sizes[d] for d in sdims)
    latname = next((n for n in LAT_NAMES if n in ds.variables), None)
    lonname = next((n for n in LON_NAMES if n in ds.variables), None)
    if latname is None:
        raise RuntimeError(f"tos: no latitude variable among {list(ds.variables)}")

    def field(name):
        v = ds[name]
        if "time" in v.dims:
            v = v.isel(time=0)
        return v, np.asarray(v.broadcast_like(da.isel(time=0)).transpose(*sdims).values, dtype=float)
    latv, lat2 = field(latname)
    lon2 = field(lonname)[1] if lonname else None
    regular = latv.ndim == 1 and len(sdims) == 2 and latv.dims[0] in sdims
    info = dict(tos_shape="x".join(map(str, shape)), tos_lat=latname, tos_lon=lonname or "")

    area, asrc = None, ""
    fx, src = open_fixed(model, "areacello", areacello_store)
    if fx is not None:
        av = fx["areacello"].squeeze(drop=True)
        if av.shape == shape:
            area, asrc = np.asarray(av.values, dtype=float), src
        elif len(shape) == 2 and av.shape == shape[::-1]:
            area, asrc = np.asarray(av.values, dtype=float).T, src + " (transposed)"
        else:
            info["areacello_note"] = f"shape {av.shape} != tos {shape}, ignored"
    if area is None and "area" in ds.variables and ds["area"].shape == shape:   # IPSL
        area, asrc = np.asarray(ds["area"].values, dtype=float), "area variable in tos store"
    if area is not None and regular:
        # Published areacello with wrong units or values (MCM-UA-1-0 is low by ~160x):
        # on a regular grid, check against areas from the latitude bounds.
        published, psrc, area = area, asrc, None
    else:
        published = None
    if area is None and regular:
        ren = {}
        if latv.dims[0] != "lat":
            ren[latv.dims[0]] = "lat"
        other = [d for d in sdims if d != latv.dims[0]][0]
        if other != "lon":
            ren[other] = "lon"
        a2, _, _ = regular_areas(ds.rename(ren), "tos")
        area = a2 if sdims.index(latv.dims[0]) == 0 else a2.T
        asrc = "computed from latitude bounds (regular grid)"
        if published is not None:
            pos = np.isfinite(published) & (published > 0)
            r = float(np.median(published[pos] / area[pos])) if pos.any() else np.nan
            if 0.8 <= r <= 1.2:
                area, asrc = published, psrc
            else:
                info["areacello_note"] = f"published areacello / computed = {r:.3g}, ignored"
    if area is None:
        area = vertex_areas(ds, shape)
        asrc = "computed from cell vertices"
    if area is None:
        raise RuntimeError(f"tos on a non-regular grid {shape}: no areacello and no vertices")
    area = np.nan_to_num(area, nan=0.0)
    area[(area < 0) | (area > 1e12)] = 0.0

    frac, fsrc = np.ones(shape), "none (weight 1 on valid tos cells)"
    fx, src = open_fixed(model, "sftof", sftof_store)
    if fx is not None:
        fv = fx["sftof"].squeeze(drop=True)
        if fv.shape == shape:
            v = np.nan_to_num(np.asarray(fv.values, dtype=float), nan=0.0)
            v[(v < 0) | (v > 1e3)] = 0.0
            v = v / 100.0 if v.max() > 1.5 else v
            # Accept sftof only if it agrees with the tos mask: some published fields
            # are misaligned with the tos grid (BCC-CSM2-MR: 26% of valid tos area has
            # sftof = 0).
            t0 = np.asarray(da.isel(time=0).transpose(*sdims).values, dtype=float)
            ok = np.isfinite(t0) & (np.abs(t0) < 1e4)
            share = float((area * ok * (v > 0)).sum() / max((area * ok).sum(), 1e-30))
            info["sftof_valid_share"] = share
            if share >= 0.98:
                frac, fsrc = v, src
            else:
                info["sftof_note"] = f"sftof > 0 on only {share:.2f} of valid tos area, ignored"
        else:
            info["sftof_note"] = f"shape {fv.shape} != tos {shape}, ignored"
    if fsrc.startswith("none") and regular and model in ATM_GRID and sdims.index(latv.dims[0]) == 0:
        # tos on the atmosphere grid with no sftof (GISS): ocean fraction = 1 - land fraction
        alat, alon, af = ATM_GRID[model]
        olon = np.asarray(ds[lonname].values, dtype=float) if lonname else None
        if af.shape == shape and np.allclose(np.asarray(latv.values, dtype=float), alat, atol=1e-2) \
                and olon is not None and olon.ndim == 1 and np.allclose(olon % 360, alon % 360, atol=1e-2):
            frac, fsrc = 1.0 - af, "1 - sftlf (tos on the atmosphere grid)"
    w = (area * frac).ravel()
    latf = lat2.ravel()
    bad = ~np.isfinite(latf) | (np.abs(latf) > 90.01)
    if lon2 is not None:
        bad |= ~np.isfinite(lon2.ravel())
    info.update(areacello_src=asrc, sftof_src=fsrc,
                bad_coord_area_share=float(w[bad].sum() / max(w.sum(), 1e-30)))
    w[bad] = 0.0
    box = band_index(np.where(bad, 0.0, latf)) * NL
    if lon2 is not None:
        box = box + lon_index(np.where(bad, 0.0, lon2.ravel()))
    return dict(w=w, box=box, sdims=sdims, info=info, has_lon=lon2 is not None)


def reduce_tos(zstore: str, sic_store: str, model: str, areacello_store, sftof_store, cache: dict):
    ds = clean_time(open_store(zstore))
    if "w" not in cache:
        cache.update(ocean_grid(ds, model, areacello_store, sftof_store))
    w, box, sdims = cache["w"], cache["box"], cache["sdims"]
    da = ds["tos"].transpose("time", *sdims)
    n = w.size
    if int(np.prod(da.shape[1:])) != n:
        raise RuntimeError("tos grid differs between historical and scenario stores")
    ym = ym_of(ds)
    sic, sic_note = None, "no siconc store"
    if sic_store:
        try:
            dsi = clean_time(open_store(sic_store))
            si = dsi["siconc"]
            idims = [d for d in si.dims if d != "time"]
            if tuple(dsi.sizes[d] for d in idims) != tuple(ds.sizes[d] for d in sdims):
                sic_note = "siconc grid shape differs from tos"
            elif not np.array_equal(ym_of(dsi), ym):
                sic_note = "siconc months differ from tos"
            else:
                sic, sic_note = si.transpose("time", *idims), "ok"
        except Exception as e:
            sic_note = f"siconc open failed: {type(e).__name__}"
    order = np.argsort(box, kind="stable")
    present, starts = np.unique(box[order], return_index=True)
    w_o = w[order]
    step = int(np.clip(3e7 // n, 6, 480))
    T = da.sizes["time"]
    out = {k: np.zeros((T, NB * NL)) for k in ("s", "w", "so", "wo", "wi")}
    unit, zero_share, sic_scale = "", 0.0, None
    for i in range(0, T, step):
        sl = slice(i, i + step)
        x = np.asarray(da.isel(time=sl).values, dtype=np.float64).reshape(-1, n)[:, order]
        valid = np.isfinite(x) & (np.abs(x) < 1e4) & (w_o > 0)
        if i == 0:
            unit = "K" if np.mean(x[valid]) > 100 else "degC"
            zero_share = float((w_o * (valid[0] & (x[0] == 0.0))).sum() / (w_o * valid[0]).sum())
        if unit == "K":
            x = x - 273.15
        wv = valid * w_o
        xv = np.where(valid, x, 0.0) * w_o
        out["s"][sl][:, present] = np.add.reduceat(xv, starts, axis=1)
        out["w"][sl][:, present] = np.add.reduceat(wv, starts, axis=1)
        if sic is not None:
            c = np.asarray(sic.isel(time=sl).values, dtype=np.float64).reshape(-1, n)[:, order]
            c = np.where(np.isfinite(c) & (np.abs(c) < 1e3), c, 0.0)
            if sic_scale is None:
                sic_scale = 0.01 if c.max() > 1.5 else 1.0
            c = np.clip(c * sic_scale, 0.0, 1.0)
            out["so"][sl][:, present] = np.add.reduceat(xv * (1 - c), starts, axis=1)
            out["wo"][sl][:, present] = np.add.reduceat(wv * (1 - c), starts, axis=1)
            out["wi"][sl][:, present] = np.add.reduceat(wv * c, starts, axis=1)
    if sic is None:
        for k in ("so", "wo", "wi"):
            out[k][:] = np.nan
    out = {k: v.reshape(T, NB, NL) for k, v in out.items()}
    info = dict(cache["info"], tos_units=unit, tos_exact_zero_share=zero_share, siconc=sic_note)
    return ym, out, info


# ------------------------------------------------------------ joining -------
def key(ym):
    return ym[:, 0] * 12 + ym[:, 1] - 1


def splice(ym_h, ym_s, h: dict, s: dict, axis: dict):
    """hist months before the scenario's first month, then the scenario."""
    keep = key(ym_h) < key(ym_s).min()
    out = {k: np.concatenate([np.compress(keep, h[k], axis=axis[k]), s[k]], axis=axis[k]) for k in h}
    ym = np.concatenate([ym_h[keep], ym_s])
    if np.any(np.diff(key(ym)) != 1):
        raise RuntimeError("joined series has gaps or duplicate months")
    return ym, out


def acquire_one(row) -> dict:
    rid = f"{row.model}__{row.member}"
    t0 = time.time()
    info = dict(run=rid, model=row.model, member=row.member, source=row.source)
    try:
        ym_h, th, areas, bh, box_area, ti, f = reduce_tas(row.tas_hist, None, row.model, row.sftlf)
        ym_s, ts, areas_s, bs, _, _, _ = reduce_tas(row.tas_scen, f, row.model, row.sftlf)
        if not np.allclose(areas, areas_s, rtol=1e-5):      # bounds stored as float32 in some files
            raise RuntimeError("tas grid differs between historical and scenario stores")
        ym, A = splice(ym_h, ym_s, dict(sum=th, box=bh), dict(sum=ts, box=bs), dict(sum=1, box=1))
        t1 = time.time()
        cache: dict = {}
        ymo_h, oh, oi = reduce_tos(row.tos_hist, row.sic_hist, row.model, row.areacello, row.sftof, cache)
        ymo_s, os_, oi2 = reduce_tos(row.tos_scen, row.sic_scen, row.model, row.areacello, row.sftof, cache)
        ymo, O = splice(ymo_h, ymo_s, oh, os_, {k: 0 for k in oh})
        common = np.intersect1d(key(ym), key(ymo))
        ia, io = np.isin(key(ym), common), np.isin(key(ymo), common)
        O = {k: v[io] for k, v in O.items()}
        with np.errstate(invalid="ignore", divide="ignore"):
            box_tos = np.where(O["w"] > 0, O["s"] / O["w"], np.nan).astype(np.float32)
            box_ice = np.where(O["w"] > 0, O["wi"] / O["w"], np.nan).astype(np.float32)
        band = {k: v.sum(axis=2) for k, v in O.items()}
        np.savez_compressed(
            RUNS / f"{rid}.npz", ym=ym[ia], band_edges=EDGES, tas_keys=np.array(TAS_KEYS),
            tas_sum=A["sum"][:, ia], tas_area=areas,
            box_tas_land=A["box"][0][ia], box_tas_ocean=A["box"][1][ia],
            box_area_land=box_area[0], box_area_ocean=box_area[1],
            tos_sum=band["s"], tos_w=band["w"], tos_open_sum=band["so"], tos_open_w=band["wo"],
            ice_w=band["wi"], box_tos=box_tos, box_tos_w=O["w"][0], box_ice_frac=box_ice)
        ow = band["w"].sum(axis=1)
        sic_ok = oi["siconc"] == "ok" and oi2["siconc"] == "ok"
        info.update(ti, **oi, status="ok", siconc_scen=oi2["siconc"], has_box_lon=cache["has_lon"],
                    first_year=int(ym[ia][0, 0]), last_year=int(ym[ia][-1, 0]), n_months=int(ia.sum()),
                    ocean_area_1e14=float(ow[0] / 1e14), ocean_area_min_1e14=float(ow.min() / 1e14),
                    ocean_area_max_1e14=float(ow.max() / 1e14),
                    ice_area_mean_1e12=float(np.nanmean(band["wi"].sum(axis=1)) / 1e12) if sic_ok else np.nan,
                    tas_hist_version=row.tas_hist_version, tas_scen_version=row.tas_scen_version,
                    tos_hist_version=row.tos_hist_version, tos_scen_version=row.tos_scen_version,
                    tos_grid=row.tos_grid, sec_tas=round(t1 - t0), sec_tos=round(time.time() - t1))
    except Exception as e:
        info.update(status=f"failed: {type(e).__name__}: {e}"[:300])
        log(traceback.format_exc(limit=4))
    finally:
        import shutil
        for d in (DATA / "tmp").glob(f"{row.model}__*"):      # raw ESGF files: never kept
            shutil.rmtree(d, ignore_errors=True)
    return info


def esgf_rows(man: pd.DataFrame) -> pd.DataFrame:
    """Fill the store columns of ESGF-sourced models with 'esgf:<listing key>'."""
    rows = []
    for r in man.to_dict("records"):
        k = lambda exp, var: f"{r['model']}|{r['hist_member'] if exp == 'historical' else r['member']}|{exp}|{var}"
        c = {(e, v): esgf_candidates(k(e, v)) for e in ("historical", "ssp245")
             for v in ("tas", "tos", "siconc")}
        if not all(c[(e, v)] for e in ("historical", "ssp245") for v in ("tas", "tos")):
            log(f"  {r['model']}: tas/tos not listed on a reachable ESGF node, skipped")
            continue
        tg = c[("historical", "tos")][0]["grid"]
        sic_ok = all(c[(e, "siconc")] and c[(e, "siconc")][0]["grid"] == tg
                     for e in ("historical", "ssp245"))
        r.update(tos_grid=tg, tas_hist="esgf:" + k("historical", "tas"),
                 tas_scen="esgf:" + k("ssp245", "tas"), tos_hist="esgf:" + k("historical", "tos"),
                 tos_scen="esgf:" + k("ssp245", "tos"),
                 sic_hist="esgf:" + k("historical", "siconc") if sic_ok else "",
                 sic_scen="esgf:" + k("ssp245", "siconc") if sic_ok else "",
                 tas_hist_version=c[("historical", "tas")][0]["version"],
                 tas_scen_version=c[("ssp245", "tas")][0]["version"],
                 tos_hist_version=c[("historical", "tos")][0]["version"],
                 tos_scen_version=c[("ssp245", "tos")][0]["version"])
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(DATA / "pilot_manifest.csv"))
    ap.add_argument("--only", help="regex on model name")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--source", choices=["pangeo", "esgf"], default="pangeo")
    a = ap.parse_args()
    man = pd.read_csv(a.manifest).fillna("")
    man = man[man.source == a.source]
    if a.source == "esgf":
        man = esgf_rows(man)
    if a.only:
        man = man[man.model.str.contains(a.only, regex=True)]
    RUNS.mkdir(parents=True, exist_ok=True)
    rows = [r for r in man.itertuples()
            if a.redo or not (RUNS / f"{r.model}__{r.member}.npz").exists()]
    meta_f = DATA / ("runs_meta.csv" if a.source == "pangeo" else "runs_meta_esgf.csv")
    log(f"fetching {len(rows)} runs with {a.workers} workers")
    with cf.ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(acquire_one, r): r.model for r in rows}
        for n, fut in enumerate(cf.as_completed(futs), 1):
            m = fut.result()
            with LOCK:
                meta = pd.read_csv(meta_f).to_dict("records") if meta_f.exists() else []
                meta.append(m)
                pd.DataFrame(meta).drop_duplicates("run", keep="last").to_csv(meta_f, index=False)
            log(f"  [{n}/{len(rows)}] {m['run']}: {m['status'][:200]} "
                f"(tas {m.get('sec_tas', '-')} s, tos {m.get('sec_tos', '-')} s, "
                f"ocean {m.get('ocean_area_1e14', float('nan')):.3f}e14 m2, "
                f"land {m.get('land_frac', float('nan')):.3f}, sic {m.get('siconc', '-')})")


if __name__ == "__main__":
    main()

"""
Place the observed land/ocean warming ratio within the CMIP6 one-member-per-model
distribution, per SST product. See METHODS.md.

Reads outputs/model_ratios.csv and the observational land and ocean ensembles in
data/obs/ (fetched from github.com/hausfath/land_ocean_ensembles by
scripts/fetch_obs.py). Writes
  outputs/model_summary.csv     across-model median, 5-95%, min-max per definition and metric
  outputs/model_vs_obs.csv      Pr(model ratio < obs ratio) per SST product, 90% bootstrap interval
  outputs/benchmark_JR.csv      check against Johnson & Rugenstein (arXiv:2606.19581)

    python scripts/fetch_obs.py
    python scripts/compare_obs.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
OBS = HERE / "data" / "obs"
OUT = HERE / "outputs"
BASE = (1850, 1900)

SEED = 44
N_OBS = 200_000          # obs paired draws per product
N_BOOT = 2000            # model resamples
PRODUCTS = ("HadSST4", "DCENT", "COBE-SST3", "ERSSTv6", "All")
METRICS = {"warming 2016-2025": ("warming", (2016, 2025)),
           "warming 2011-2020": ("warming", (2011, 2020)),
           "trend 1950-2025": ("trend", (1950, 2025)),
           "trend 1979-2025": ("trend", (1979, 2025)),
           "trend 1980-2014": ("trend", (1980, 2014))}
PRIMARY = ("warming 2016-2025", "trend 1979-2025")
INSTITUTIONS = HERE / "data" / "model_institutions.csv"
JR = dict(mean=1.78, lo=1.34, hi=2.23, n=43)     # verified against the paper 2026-12-01


# The two functions below are the definitions used for the observational ratio in
# land_ocean_ensembles/compute_land_ocean_ratio.py, copied so that this repository
# does not import code from another one.
def warming(df, recent, base=BASE):
    """Per-member warming = mean(recent) - mean(base), shape (n_members,)."""
    yr = df["year"].values
    M = df.drop(columns="year").values
    return (M[(yr >= recent[0]) & (yr <= recent[1])].mean(0)
            - M[(yr >= base[0]) & (yr <= base[1])].mean(0))


def trend(df, period):
    """Per-member OLS trend over `period` (inclusive), degC/decade."""
    yr = df["year"].values
    M = df.drop(columns="year").values
    s = (yr >= period[0]) & (yr <= period[1])
    x = yr[s] - yr[s].mean()
    return (x[:, None] * (M[s] - M[s].mean(0))).sum(0) / (x ** 2).sum() * 10


def wquant(x, w, q):
    o = np.argsort(x)
    c = (np.cumsum(w[o]) - 0.5 * w[o]) / w.sum()
    return np.interp(q, c, x[o])


def p_below(model, obs, w=None):
    """Pr(model ratio < obs ratio), averaged over obs draws; model weights w."""
    w = np.ones(len(model)) / len(model) if w is None else w / w.sum()
    o = np.argsort(model)
    cdf = np.concatenate([[0.0], np.cumsum(w[o])])
    return float(cdf[np.searchsorted(model[o], obs, side="left")].mean())


def main() -> None:
    rng = np.random.default_rng(SEED)
    res = pd.read_csv(OUT / "model_ratios.csv")
    land = pd.read_csv(OBS / "land_ensemble.csv")
    ocean = pd.read_csv(OBS / "ocean_ensemble.csv")
    prod = pd.read_csv(OBS / "ocean_ensemble_manifest.csv").set_index("member").loc[
        ocean.columns[1:], "sst_product"].values
    inst = pd.read_csv(INSTITUTIONS).set_index("model").institution

    # ---- across-model summary
    g = res.groupby(["metric", "definition"])
    summ = g.agg(n=("ratio", "size"), ratio_med=("ratio", "median"),
                 ratio_p05=("ratio", lambda x: x.quantile(0.05)),
                 ratio_p95=("ratio", lambda x: x.quantile(0.95)),
                 ratio_min=("ratio", "min"), ratio_max=("ratio", "max"),
                 ratio_mean=("ratio", "mean"), land_med=("land", "median"),
                 ocean_med=("ocean", "median"), diff_med=("diff", "median")).reset_index()
    summ.to_csv(OUT / "model_summary.csv", index=False, float_format="%.4f")

    # ---- obs draws per product and metric
    obs = {}
    for mname, (kind, period) in METRICS.items():
        fn = warming if kind == "warming" else trend
        L, O = fn(land, period), fn(ocean, period)
        for p in PRODUCTS:
            o = O if p == "All" else O[prod == p]
            li, oi = rng.integers(0, len(L), N_OBS), rng.integers(0, len(o), N_OBS)
            obs[(mname, p)] = dict(ratio=L[li] / o[oi], land=np.median(L), ocean=np.median(o))

    # ---- Pr(model < obs)
    rows = []
    for (mname, definition), d in res.groupby(["metric", "definition"]):
        if mname not in METRICS:
            continue
        d = d.dropna(subset=["ratio"])
        m = d.ratio.values
        inst_d = d.model.map(inst).fillna(d.model).values
        w_inst = 1.0 / pd.Series(inst_d).map(pd.Series(inst_d).value_counts()).values
        not_ec = ~d.model.str.startswith("EC-Earth3").values
        for p in PRODUCTS:
            ob = obs[(mname, p)]["ratio"]
            sub = ob[rng.integers(0, len(ob), 20_000)]
            boot = [p_below(m[i], sub) for i in rng.integers(0, len(m), (N_BOOT, len(m)))]
            rows.append(dict(
                metric=mname, definition=definition, sst_product=p, n_models=len(m),
                obs_ratio_med=np.median(ob), obs_ratio_p05=np.percentile(ob, 5),
                obs_ratio_p95=np.percentile(ob, 95),
                model_ratio_med=np.median(m), model_p05=np.percentile(m, 5),
                model_p95=np.percentile(m, 95),
                p_model_below_obs=p_below(m, ob), p_lo=np.percentile(boot, 5),
                p_hi=np.percentile(boot, 95),
                n_models_above_obs_median=int((m > np.median(ob)).sum()),
                p_inst_weighted=p_below(m, ob, w_inst),
                p_no_ecearth=p_below(m[not_ec], ob),
                obs_land=ob_land(obs, mname, p), obs_ocean=obs[(mname, p)]["ocean"],
                model_land_med=d.land.median(), model_ocean_med=d.ocean.median()))
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(OUT / "model_vs_obs.csv", index=False, float_format="%.4f")

    # ---- benchmark
    b = res[(res.definition == "JR_tas50_70S70N") & (res.metric == "trend 1979-2025")].ratio
    bench = pd.DataFrame([dict(source="Johnson & Rugenstein 2026 (SSP5-8.5, 43 models)", **JR),
                          dict(source="this analysis (SSP2-4.5, one member per model)",
                               mean=b.mean(), lo=b.min(), hi=b.max(), n=len(b))])
    bench.to_csv(OUT / "benchmark_JR.csv", index=False, float_format="%.3f")
    print("Benchmark (tas/tas, f>0.5 land, 70S-70N, 1979-2025 trend ratio):")
    print(bench.round(3).to_string(index=False))
    ok = abs(b.mean() - JR["mean"]) <= 0.05 and abs(b.min() - JR["lo"]) <= 0.15 \
        and abs(b.max() - JR["hi"]) <= 0.15
    print("  pass criterion (mean within 0.05, range ends within 0.15):", "PASS" if ok else "FAIL")

    pd.set_option("display.width", 250)
    for mname in PRIMARY:
        print(f"\n=== {mname}: across-model ratio by definition ===")
        s = summ[summ.metric == mname].set_index("definition")
        print(s[["n", "ratio_med", "ratio_p05", "ratio_p95", "ratio_min", "ratio_max",
                 "land_med", "ocean_med"]].round(2).to_string())
        print(f"\n=== {mname}: Pr(model < obs) by SST product ===")
        c = cmp_[(cmp_.metric == mname) & cmp_.definition.isin(
            ["tas_land/tos", "tas_land_noAnt/tos", "tas_land_noAnt/tos_open",
             "tas_land_noAnt/tos_icefill", "tas_land/tas_ocean"])]
        print(c[["definition", "sst_product", "obs_ratio_med", "model_ratio_med", "model_p05",
                 "model_p95", "p_model_below_obs", "p_lo", "p_hi", "n_models_above_obs_median",
                 "p_inst_weighted", "p_no_ecearth"]].round(2).to_string(index=False))


def ob_land(obs, mname, p):
    return obs[(mname, p)]["land"]


if __name__ == "__main__":
    main()

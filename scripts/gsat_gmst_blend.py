"""
Rough estimate of how much faster CMIP6 global air temperature (GSAT, global tas)
warms than a blended land-air / sea-surface global mean (GMST), from the series in
outputs/model_series.csv. No gridded fields are needed.

For each model, GMST = f_land * land tas + (1 - f_land) * ocean series, with
f_land the model's global land fraction (outputs/validation.csv) and the ocean
series one of
  tos_icefill  SST with air temperature over sea ice (closest to infilled obs products)
  tos_open     SST, open water only (5-degree boxes with > 15% ice dropped)
  tos_60       SST, 60S-60N only
  tos          SST, all ocean (under-ice water near freezing; an upper bound)
Reduced-domain ocean series are weighted by the full ocean fraction, i.e. the
missing ocean is implicitly filled with the mean of the rest. See METHODS.md.

Writes outputs/gsat_gmst_blend.csv (per model) and prints across-model summaries.

    python scripts/gsat_gmst_blend.py
"""
from pathlib import Path

import pandas as pd

from compute_model_ratios import metric

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
METRICS = ["warming 2016-2025", "trend 1979-2025"]
OCEANS = ["tos_icefill", "tos_open", "tos_60", "tos"]


def main() -> None:
    s = pd.read_csv(OUT / "model_series.csv")
    v = pd.read_csv(OUT / "validation.csv").set_index("model")
    rows = []
    for model, g in s.groupby("model"):
        g = g.set_index("year")
        fl = v.loc[model, "land_frac"]
        for m in METRICS:
            land, gsat = metric(g["land"], m), metric(g["global_tas"], m)
            for oc in OCEANS:
                if oc not in g or not g[oc].notna().any():
                    continue
                gmst = fl * land + (1 - fl) * metric(g[oc], m)
                rows.append(dict(model=model, metric=m, ocean=oc, gsat=gsat, gmst=gmst,
                                 diff=gsat - gmst, pct=100 * (gsat - gmst) / gsat))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "gsat_gmst_blend.csv", index=False, float_format="%.5f")
    q = lambda x, p: x.quantile(p)
    summ = d.groupby(["metric", "ocean"], sort=False).agg(
        n=("diff", "size"), gsat_med=("gsat", "median"), diff_med=("diff", "median"),
        diff_p05=("diff", lambda x: q(x, .05)), diff_p95=("diff", lambda x: q(x, .95)),
        pct_med=("pct", "median"), pct_p05=("pct", lambda x: q(x, .05)),
        pct_p95=("pct", lambda x: q(x, .95)))
    print("GSAT minus blended GMST (degC for warming, degC/decade for trend; pct of GSAT)")
    print(summ.round(3).to_string())


if __name__ == "__main__":
    main()

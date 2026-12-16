"""
Figures: CMIP6 land/ocean warming ratios against the observed ratio, pooled and
by SST product.
  outputs/land_ocean_ratio_cmip6_vs_obs.png          tas/tos and tas/tas
  outputs/land_ocean_ratio_cmip6_vs_obs_seaice.png   plus sea-ice treatments of the model ocean

Model ratios are computed from outputs/model_series.csv with the metric
definitions of compute_model_ratios.py (land = all land, fraction-weighted, in
every row); observed ratios are read from outputs/model_vs_obs.csv.

    python scripts/plot_ratio_comparison.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compute_model_ratios import metric  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
C_TOS, C_VAR, C_TAS = "#257de0", "#6a4ce2", "#f47230"
PANELS = [("warming 2016-2025", "Warming, 2016–2025 relative to 1850–1900"),
          ("trend 1979-2025", "Linear trend, 1979–2025")]
PRODUCTS = ["All", "HadSST4", "DCENT", "COBE-SST3", "ERSSTv6"]
PLABEL = {"All": "All SST products pooled"}
XLIM = (1.15, 3.2)
ROW = 1.85                                   # vertical spacing of model rows

# (ocean series, colour, label, SST products whose sea-ice treatment is closest to the row)
ROWS_MAIN = [
    ("tos", C_TOS, "Land air temp. ÷\nsea surface temp.\n(tas / tos)", ()),
    ("tas_ocean", C_TAS, "Land air temp. ÷\nmarine air temp.\n(tas / tas)", ()),
]
ROWS_ICE = [
    ("tos", C_TOS, "SST, all ocean\n(under-ice water\nnear freezing)", ("COBE-SST3",)),
    ("tos_open", C_VAR, "SST, open water only\n(boxes with >15%\nsea ice dropped)",
     ("HadSST4", "ERSSTv6")),
    ("tos_icefill", C_VAR, "SST, with air temp.\nover sea ice", ("DCENT",)),
    ("tos_60", C_VAR, "SST, 60°S–60°N only", ()),
    ("tas_ocean", C_TAS, "Marine air temp.,\nall ocean (tas / tas)", ()),
]


def model_ratios() -> pd.DataFrame:
    """Ratio of all-land tas change to each ocean series' change, per model and metric."""
    s = pd.read_csv(OUT / "model_series.csv")
    rows = []
    for model, g in s.groupby("model"):
        g = g.set_index("year")
        for m, _ in PANELS:
            land = metric(g["land"], m)
            for oc in ("tos", "tos_open", "tos_icefill", "tos_60", "tas_ocean"):
                if oc in g and g[oc].notna().any():
                    rows.append(dict(model=model, metric=m, ocean=oc, ratio=land / metric(g[oc], m)))
    return pd.DataFrame(rows)


def swarm(x, width=0.028, step=0.085, cap=0.36):
    """Deterministic beeswarm offsets: stack points that fall within `width`."""
    order = np.argsort(x)
    y = np.zeros(len(x))
    placed = []
    for i in order:
        k = 0
        while True:
            off = ((k + 1) // 2) * step * (1 if k % 2 else -1)
            if all(abs(x[i] - px) > width or abs(off - py) > step * 0.9 for px, py in placed):
                break
            k += 1
        y[i] = float(np.clip(off, -cap, cap))
        placed.append((x[i], off))
    return y


def draw(rows, res, cmp_, fname, title, subtitle, footnote):
    plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.edgecolor": INK2,
                         "axes.linewidth": 0.8, "xtick.color": INK2, "ytick.color": INK})
    nr = len(rows)
    y_rows = [0.9 + ROW * (nr - 1 - i) for i in range(nr)]          # top row first
    sep = y_rows[0] + (1.35 if any(r[3] for r in rows) else 1.0)
    y_obs = {p: sep + 3.75 - i * 0.8 for i, p in enumerate(PRODUCTS)}
    ytop = sep + 4.4
    nfoot = footnote.count("\n") + 1
    foot = 0.85 + 0.235 * nfoot                      # inches reserved below the x-axis label
    height = 1.67 + foot + 0.72 * (ytop + 0.15)
    fig, axes = plt.subplots(1, 2, figsize=(14, height), sharey=True)
    inch = 1 / height
    fig.subplots_adjust(left=0.2, right=0.975, top=1 - 1.67 * inch, bottom=(foot + 0.4) * inch, wspace=0.07)
    for ax, (mname, ptitle) in zip(axes, PANELS):
        o = cmp_[(cmp_.metric == mname) & (cmp_.definition == "tas_land/tos")].set_index("sst_product")
        pooled = o.loc["All"]
        ax.axvspan(pooled.obs_ratio_p05, pooled.obs_ratio_p95, color="#000000", alpha=0.06, lw=0)
        ax.axvline(pooled.obs_ratio_med, color=INK, lw=1.0, ls=(0, (4, 3)), zorder=1)
        for p in PRODUCTS:
            r, y = o.loc[p], y_obs[p]
            big = p == "All"
            ax.plot([r.obs_ratio_p05, r.obs_ratio_p95], [y, y], color=INK, lw=2.6 if big else 1.6,
                    solid_capstyle="round", zorder=3)
            ax.plot(r.obs_ratio_med, y, "D" if big else "o", ms=10 if big else 7.5, color=INK,
                    mec="white", mew=1.4, zorder=4)
            ax.text(r.obs_ratio_p95 + 0.04, y, f"{r.obs_ratio_med:.2f}", va="center", ha="left",
                    fontsize=11.5, color=INK, fontweight="bold" if big else "normal")
        for (oc, c, _, matched), y in zip(rows, y_rows):
            for prod in matched:              # observed median of the matching SST product(s)
                xm = o.loc[prod].obs_ratio_med
                ax.plot(xm, y + 0.56, "o", ms=8.5, color=INK, mec="white", mew=1.4, zorder=4)
                ax.plot([xm, xm], [y - 0.58, y + 0.56], color=INK, lw=0.9, zorder=2)
                ax.text(xm, y + 0.72, f"{prod} {xm:.2f}", ha="center", va="bottom",
                        fontsize=10, color=INK, zorder=5,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.8))
            x = res[(res.metric == mname) & (res.ocean == oc)].ratio.values
            ax.scatter(x, y + swarm(x), s=44, color=c, alpha=0.8, edgecolor="white", linewidth=0.9,
                       zorder=3)
            q05, q50, q95 = np.percentile(x, [5, 50, 95])
            yb = y - 0.58
            ax.plot([q05, q95], [yb, yb], color=c, lw=2.6, solid_capstyle="round", zorder=3)
            ax.plot(q50, yb, "D", ms=9, color=c, mec="white", mew=1.4, zorder=4)
            ax.text(q95 + 0.04, yb, f"{q50:.2f}", va="center", ha="left", fontsize=11.5,
                    color=INK, fontweight="bold", zorder=5,
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.0))
            if len(rows) > 2:
                ax.text(XLIM[1] - 0.02, y - 0.58, f"n = {len(x)}", va="center", ha="right",
                        fontsize=10, color=INK2)
        ax.axhline(sep, color=GRID, lw=1.0)
        ax.set_xlim(*XLIM)
        ax.set_ylim(-0.15, ytop)
        ax.set_title(ptitle, fontsize=14, color=INK, loc="left", pad=12, fontweight="bold")
        ax.set_xlabel("Land warming ÷ ocean warming (ratio, unitless)", fontsize=12.5, color=INK,
                      labelpad=8)
        ax.xaxis.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=11.5)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    ax = axes[0]
    ax.set_yticks(list(y_obs.values()) + [y - 0.2 for y in y_rows])
    ax.set_yticklabels([PLABEL.get(p, p) for p in PRODUCTS] + [r[2] for r in rows], fontsize=12)
    for lab in ax.get_yticklabels()[len(PRODUCTS):]:
        lab.set_fontweight("bold")
    ax.get_yticklabels()[0].set_fontweight("bold")
    tr = ax.get_yaxis_transform()
    xl = -0.46
    ax.text(xl, ytop - 0.07, "OBSERVATIONS", transform=tr, fontsize=10.5, color=INK2,
            fontweight="bold", va="bottom", ha="left")
    head = f"CMIP6 MODELS (n = {res.model.nunique()})" if len(rows) == 2 else \
        "CMIP6: LAND AIR TEMP. ÷ …"
    ax.text(xl, sep - 0.17, head, transform=tr, fontsize=10.5, color=INK2, fontweight="bold",
            va="top", ha="left")
    for (_, c, _, _), y in zip(rows, y_rows):
        ax.plot(xl + 0.015, y - 0.2, "s", ms=9, color=c, transform=tr, clip_on=False)
    fig.text(0.02, 1 - 0.34 * inch, title, fontsize=17.5, fontweight="bold", color=INK, va="top")
    fig.text(0.02, 1 - 0.82 * inch, subtitle, fontsize=12.5, color=INK2, va="top")
    fig.text(0.02, (foot - 0.42) * inch, footnote, fontsize=10.5, color=INK2, va="top", linespacing=1.5)
    f = OUT / fname
    fig.savefig(f, dpi=200, facecolor="white")
    fig.savefig(f.with_suffix(".pdf"), facecolor="white")
    plt.close(fig)
    print(f)


def main() -> None:
    res = model_ratios()
    cmp_ = pd.read_csv(OUT / "model_vs_obs.csv")
    common = "Dots: one member per model, CMIP6 historical + SSP2-4.5. Diamonds and bars: median " \
             "and 5–95% range (across models; across the observational ensemble).\n" \
             "Dashed line and grey band: pooled observed median and 5–95% range. Observed ratios " \
             "pair the land air temperature ensemble with the SST ensemble, overall and by SST product."
    draw(ROWS_MAIN, res, cmp_, "land_ocean_ratio_cmip6_vs_obs.png",
         "CMIP6 models reproduce the observed land/ocean warming ratio "
         "when the ocean is measured the same way",
         "Observed ratios use land air temperature over sea surface temperature. Model ratios that "
         "use air temperature over the ocean (tas / tas) are not comparable.", common)
    # medians of the all-ocean row on the models that have the ice-aware variants
    ice_models = set(res[res.ocean == "tos_icefill"].model)
    sub = res[(res.ocean == "tos") & res.model.isin(ice_models)].groupby("metric").ratio.median()
    note = common + (
        f"\nSea-ice variants need sea-ice concentration on the SST grid ({len(ice_models)} models); "
        f"on those models the all-ocean SST median is {sub['warming 2016-2025']:.2f} (warming) and "
        f"{sub['trend 1979-2025']:.2f} (trend).\nLand is all land in every row. Open water and "
        "air-over-ice variants use 5° box anomalies; air over ice is blended by ice fraction.\n"
        "Labelled black circles and thin lines in model rows: observed median for the SST product(s) "
        "whose sea-ice treatment is closest to that row (approximate matching).")
    draw(ROWS_ICE, res, cmp_, "land_ocean_ratio_cmip6_vs_obs_seaice.png",
         "How the model ocean is defined changes the CMIP6 land/ocean warming ratio by several tenths",
         "Same land warming in every model row; only the ocean temperature in the denominator "
         "changes. SST products differ in how they treat sea-ice areas.", note)


if __name__ == "__main__":
    main()

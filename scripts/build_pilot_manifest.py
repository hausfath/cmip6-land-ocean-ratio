"""
Pilot manifest: one member per CMIP6 model, with the Pangeo zarr stores for
tas, tos, siconc (historical + ssp245) and the fixed fields (sftlf, areacello, sftof).

Inputs
  - data/qc_runs_cmip6.csv: joined historical + SSP2-4.5 runs that passed QC in a
    companion acquisition of CMIP6 global-mean tas (409 runs, 48 models), with the
    tas grid label and dataset versions used there
  - the Pangeo CMIP6 catalogue (https://storage.googleapis.com/cmip6/pangeo-cmip6.csv);
    the rows used are archived in data/pangeo_catalog_subset.csv.gz

Member choice: lowest r-index among the model's status == ok runs for which
Pangeo holds tas and tos for both experiments. Models with no such run are
written with source = esgf (stores blank) and the lowest-r ok run.

    python scripts/build_pilot_manifest.py [path/to/pangeo-cmip6.csv]
"""
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
QC = HERE / "data" / "qc_runs_cmip6.csv"
SUB = HERE / "data" / "pangeo_catalog_subset.csv.gz"
VARS = [("tas", "Amon"), ("tos", "Omon"), ("sftlf", "fx"), ("areacello", "Ofx"),
        ("sftof", "Ofx"), ("areacella", "fx"), ("siconc", "SImon")]
TOS_GRID_PREF = {"GFDL-CM4": ["gr", "gn"]}      # 0.25 deg native grid: use the 1 deg regrid
DEFAULT_PREF = ["gn", "gr", "gr1"]


def rnum(m: str) -> int:
    return int(re.match(r"r(\d+)", m).group(1))


def main() -> None:
    ok = pd.read_csv(QC)
    models = sorted(ok.model.unique())
    if len(sys.argv) > 1:
        cat = pd.read_csv(sys.argv[1], low_memory=False)
        keep = pd.Series(False, index=cat.index)
        for v, t in VARS:
            keep |= (cat.variable_id == v) & (cat.table_id == t)
        cat = cat[keep & cat.source_id.isin(models)]
        cat = cat[cat.table_id.isin(["fx", "Ofx"]) | cat.experiment_id.isin(["historical", "ssp245"])]
        cat.to_csv(SUB, index=False)
    cat = pd.read_csv(SUB, dtype=str)

    def store(model, var, exp=None, member=None, grid=None):
        c = cat[(cat.source_id == model) & (cat.variable_id == var)]
        if exp:
            c = c[c.experiment_id == exp]
        if member:
            c = c[c.member_id == member]
        if grid:
            c = c[c.grid_label == grid]
        if c.empty:
            return None
        return c.sort_values(["version", "experiment_id", "member_id"]).iloc[-1]

    rows = []
    for model in models:
        runs = ok[ok.model == model].assign(r=lambda d: d.member.map(rnum)).sort_values("r")
        pick = None
        for r in runs.itertuples():
            th = store(model, "tas", "historical", r.hist_member, r.grid)
            ts = store(model, "tas", "ssp245", r.member, r.grid)
            oh = os_ = None
            for g in TOS_GRID_PREF.get(model, DEFAULT_PREF):
                oh = store(model, "tos", "historical", r.hist_member, g)
                os_ = store(model, "tos", "ssp245", r.member, g)
                if oh is not None and os_ is not None:
                    break
                oh = os_ = None
            if all(x is not None for x in (th, ts, oh, os_)):
                pick = (r, th, ts, oh, os_)
                break
        if pick is None:
            r = runs.iloc[0]
            rows.append(dict(model=model, member=r.member, hist_member=r.hist_member,
                             source="esgf", tas_grid=r.grid, n_ok_runs=len(runs)))
            continue
        r, th, ts, oh, os_ = pick
        g = oh.grid_label
        sic = [store(model, "siconc", e, mem, g) for e, mem in
               (("historical", r.hist_member), ("ssp245", r.member))]
        sic_ok = all(x is not None for x in sic)
        fx = {v: store(model, v, grid=(r.grid if v in ("sftlf", "areacella") else g))
              for v in ("sftlf", "areacella", "areacello", "sftof")}
        rows.append(dict(
            model=model, member=r.member, hist_member=r.hist_member, source="pangeo",
            n_ok_runs=len(runs), tas_grid=r.grid, tos_grid=g,
            tas_hist=th.zstore, tas_scen=ts.zstore, tos_hist=oh.zstore, tos_scen=os_.zstore,
            tas_hist_version=th.version, tas_scen_version=ts.version,
            tos_hist_version=oh.version, tos_scen_version=os_.version,
            sic_hist=(sic[0].zstore if sic_ok else ""), sic_scen=(sic[1].zstore if sic_ok else ""),
            tas_version_matches_ref=(str(th.version) == str(int(r.hist_version_fetched))
                                       and str(ts.version) == str(int(r.scen_version_fetched))),
            **{v: (x.zstore if x is not None else "") for v, x in fx.items()}))
    out = pd.DataFrame(rows)
    out.to_csv(HERE / "data" / "pilot_manifest.csv", index=False)
    pg = out[out.source == "pangeo"]
    print(f"{len(out)} models: {len(pg)} pangeo, {len(out) - len(pg)} esgf")
    print("esgf:", out[out.source == "esgf"].model.tolist())
    print("member != r1:", pg[pg.member.map(rnum) != 1][["model", "member"]].values.tolist())
    print("tas version differs from the reference acquisition:",
          pg[~pg.tas_version_matches_ref.astype(bool)].model.tolist())
    for v in ("sftlf", "areacello", "sftof", "sic_hist"):
        print(f"no {v}:", pg[pg[v] == ""].model.tolist())
    print("tos grid:", pg.tos_grid.value_counts().to_dict())


if __name__ == "__main__":
    main()

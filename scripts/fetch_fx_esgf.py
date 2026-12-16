"""
Fetch fixed fields (sftlf, areacello) that the Pangeo catalogue lacks, from ESGF,
into data/fx/<model>_<var>.nc. Any experiment/member of the model is accepted
(fixed fields do not depend on the run); the grid label must match the grid of
the variable it will weight. Provenance -> data/fx/provenance.csv.

    python scripts/fetch_fx_esgf.py
"""
import concurrent.futures as cf
import hashlib
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent.parent
FX = HERE / "data" / "fx"
BRIDGE = "https://esgf-node.ornl.gov/esgf-1-5-bridge"
UA = {"User-Agent": "cmip6-land-ocean-ratio/0.1"}
OK_NODES = ["esgf-node.ornl.gov", "eagle.alcf.anl.gov", "esgdata.gfdl.noaa.gov",
            "esgf-data.ucar.edu", "crd-esgf-drc.ec.gc.ca", "dpesgf03.nccs.nasa.gov",
            "cmip.bcc.cma.cn", "esgf.ceda.ac.uk", "esgf3.dkrz.de", "esgf.nci.org.au",
            "esgf-data04.diasjp.net", "esg-dn1.nsc.liu.se"]


def search(**p):
    q = dict(format="application/solr+json", limit=200, distrib="true", **p)
    for attempt in range(3):
        try:
            r = requests.get(BRIDGE, params=q, headers=UA, timeout=180)
            r.raise_for_status()
            return r.json()["response"]["docs"]
        except Exception as e:
            err = e
    print(f"  search failed {p}: {type(err).__name__}", flush=True)
    return []


def fetch_one(model: str, var: str, grid: str | None):
    dst = FX / f"{model}_{var}.nc"
    if dst.exists():
        return None
    table = "fx" if var == "sftlf" else "Ofx"
    docs = search(type="File", project="CMIP6", source_id=model, variable_id=var, table_id=table)
    docs = [d for d in docs if d.get("title", "").startswith(var + "_")]
    if grid:
        g = [d for d in docs if (d.get("grid_label") or [""])[0] == grid]
        docs = g or docs
    rank = lambda d: (OK_NODES.index(d["data_node"]) if d.get("data_node") in OK_NODES else 99)
    for d in sorted(docs, key=rank):
        url = next((u.split("|")[0] for u in d.get("url", []) if u.endswith("HTTPServer")), None)
        if not url:
            continue
        try:
            r = requests.get(url, headers=UA, timeout=(30, 300))
            r.raise_for_status()
            cs = (d.get("checksum") or [None])[0]
            if cs and hashlib.sha256(r.content).hexdigest() != cs:
                continue
            dst.write_bytes(r.content)
            return dict(model=model, var=var, file=d["title"], url=url, checksum=cs,
                        dataset=d.get("dataset_id"), grid=(d.get("grid_label") or [""])[0],
                        wanted_grid=grid)
        except Exception:
            continue
    print(f"  NOT FOUND {model} {var} ({len(docs)} file docs)", flush=True)
    return None


def main():
    man = pd.read_csv(HERE / "data" / "pilot_manifest.csv").fillna("")
    jobs = []
    for r in man.itertuples():
        if not r.sftlf:
            jobs.append((r.model, "sftlf", r.tas_grid))
        if not r.areacello:
            jobs.append((r.model, "areacello", r.tos_grid or None))
    print(len(jobs), "jobs", flush=True)
    prov = []
    with cf.ThreadPoolExecutor(6) as ex:
        for res in ex.map(lambda j: fetch_one(*j), jobs):
            if res:
                prov.append(res)
                print("  got", res["model"], res["var"], res["grid"], flush=True)
    p = FX / "provenance.csv"
    if prov:
        pd.DataFrame(prov).to_csv(p, mode="a", header=not p.exists(), index=False)


if __name__ == "__main__":
    main()

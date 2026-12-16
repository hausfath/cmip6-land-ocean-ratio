"""
File listings from ESGF for the pilot models that Pangeo cannot supply
(source == esgf in data/pilot_manifest.csv): tas, tos, siconc for historical and
ssp245 of the chosen member. Cached in data/esgf_listings.json.gz (URLs,
checksums, sizes, versions): the reproducibility record for these runs.

    python scripts/list_esgf.py
"""
import concurrent.futures as cf
import gzip
import json
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "data" / "esgf_listings.json.gz"
BRIDGE = "https://esgf-node.ornl.gov/esgf-1-5-bridge"
UA = {"User-Agent": "cmip6-land-ocean-ratio/0.1"}
NODES = ["esgf-node.ornl.gov", "eagle.alcf.anl.gov", "esgdata.gfdl.noaa.gov",
         "esgf-data.ucar.edu", "crd-esgf-drc.ec.gc.ca", "dpesgf03.nccs.nasa.gov",
         "cmip.bcc.cma.cn", "esgf.ceda.ac.uk", "esgf.nci.org.au", "esg-dn1.nsc.liu.se",
         "esgf3.dkrz.de", "esgf-data04.diasjp.net"]
TABLE = {"tas": "Amon", "tos": "Omon", "siconc": "SImon"}


def search(**p):
    q = dict(type="File", project="CMIP6", format="application/solr+json", limit=500,
             distrib="true", **p)
    for _ in range(3):
        try:
            r = requests.get(BRIDGE, params=q, headers=UA, timeout=180)
            r.raise_for_status()
            return r.json()["response"]["docs"]
        except Exception as e:
            err = e
    print("  search failed", p, type(err).__name__, flush=True)
    return None


def one(job):
    model, member, exp, var = job
    docs = search(source_id=model, experiment_id=exp, variant_label=member,
                  variable_id=var, table_id=TABLE[var])
    if docs is None:
        return job, None
    docs = [d for d in docs if d.get("title", "").startswith(var + "_")]
    ds = {}
    for d in docs:
        ds.setdefault(d["dataset_id"], []).append(d)
    cands = []
    for did, fs in ds.items():
        name, node = did.split("|")
        ver = name.rsplit(".", 1)[1].lstrip("v")
        grid = name.split(".")[-2]
        cands.append((ver, grid, node, did, fs))
    return job, [dict(version=v, grid=g, node=n, dataset_id=did,
                      files=[dict(title=f["title"], size=f.get("size"),
                                  checksum=(f.get("checksum") or [None])[0],
                                  checksum_type=(f.get("checksum_type") or ["SHA256"])[0],
                                  url=next((u.split("|")[0] for u in f.get("url", [])
                                            if u.endswith("HTTPServer")), None)) for f in fs])
                 for v, g, n, did, fs in cands]


def main():
    man = pd.read_csv(HERE / "data" / "pilot_manifest.csv").fillna("")
    man = man[man.source == "esgf"]
    cache = json.load(gzip.open(OUT, "rt")) if OUT.exists() else {}
    jobs = [(r.model, m, e, v) for r in man.itertuples()
            for e, m in (("historical", r.hist_member), ("ssp245", r.member))
            for v in ("tas", "tos", "siconc") if "|".join((r.model, m, e, v)) not in cache]
    with cf.ThreadPoolExecutor(6) as ex:
        for job, res in ex.map(one, jobs):
            if res is not None:
                cache["|".join(job)] = res
            print(job, "FAILED" if res is None else
                  [(c["version"], c["grid"], c["node"], len(c["files"]),
                    round(sum(float(f["size"] or 0) for f in c["files"]) / 1e9, 2)) for c in res],
                  flush=True)
    with gzip.open(OUT, "wt") as f:
        json.dump(cache, f)


if __name__ == "__main__":
    main()

"""
Fetch the observational land and ocean temperature ensembles used for the
model-observation comparison from the public repository
github.com/hausfath/land_ocean_ensembles, at a pinned commit, into data/obs/.
Files are checksum-verified; existing verified files are not downloaded again.

    python scripts/fetch_obs.py
"""
import hashlib
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent.parent
OBS = HERE / "data" / "obs"
COMMIT = "ab38fb232dfd51e1c898fd771f1a2867fb3cf0bd"
BASE = f"https://raw.githubusercontent.com/hausfath/land_ocean_ensembles/{COMMIT}/"
FILES = {   # name: sha256
    "land_ensemble.csv": "6d84674eec89eff4d86c94ea3328800d6e36bf0d02b16170e5cb95c97c7c60a6",
    "ocean_ensemble.csv": "35d51279c5d2ea0412c6681d17d33bf2d2a96c9451fb0c6b94be583aba323c11",
    "ocean_ensemble_manifest.csv": "2a65ed3c410aeb3d84be4b9ec15fe9d42b3378bc969e664a4812d2dd8a34c648",
}


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    OBS.mkdir(parents=True, exist_ok=True)
    for name, want in FILES.items():
        dst = OBS / name
        if dst.exists() and sha(dst) == want:
            print(f"ok       {name}")
            continue
        r = requests.get(BASE + name, headers={"User-Agent": "cmip6-land-ocean-ratio/0.1"}, timeout=300)
        r.raise_for_status()
        got = hashlib.sha256(r.content).hexdigest()
        if got != want:
            raise RuntimeError(f"{name}: checksum {got} != expected {want}")
        dst.write_bytes(r.content)
        print(f"fetched  {name} ({len(r.content) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()

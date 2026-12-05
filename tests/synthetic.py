"""Render the site from a fake forecast (no network needed). Run from repo root:
    python tests/synthetic.py
"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline"))
import snowcast  # noqa: E402

lat = np.arange(49.0, 43.0 - 0.05, -0.1)          # descending like GRIB
lon = np.arange(0.0, 20.0, 0.1)                     # 0..360 style crop
steps = np.array([24 * d for d in range(1, 11)])
LON, LAT = np.meshgrid(lon, lat)
# crude "mountains": a ridge along the Alpine arc
ridge = np.exp(-((LAT - (46.2 + 0.15 * (LON - 10))) ** 2) / 0.35) * (LON > 5.5) * (LON < 15.5)
rng = np.random.default_rng(1)
daily = []
for d in range(10):
    cx = 6 + d * 0.9
    storm = np.exp(-((LON - cx) ** 2) / 3) * (0.5 + rng.random()) * 0.025  # metres of water
    daily.append(storm * (0.3 + 1.5 * ridge))
sf = np.cumsum(daily, axis=0)
sd = 0.15 * ridge + sf * 0.8
ds = xr.Dataset(
    {"sf": (("step", "latitude", "longitude"), sf), "sd": (("step", "latitude", "longitude"), sd)},
    coords={"step": steps.astype("timedelta64[h]"), "latitude": lat, "longitude": lon},
)
run = dt.datetime(2026, 12, 5, 0, tzinfo=dt.timezone.utc)
data = snowcast.compute(snowcast.normalise(ds), run)
oro = xr.Dataset({"z": (("latitude", "longitude"), (300 + 2800 * ridge) * 9.80665)},
                 coords={"latitude": lat, "longitude": lon})
data["orography"] = snowcast.normalise(oro)["z"] / 9.80665
snowcast.build_site(data, run, "synthetic", ROOT / "site" / "data")
print("ok", [str(d) for d in data["days"]])

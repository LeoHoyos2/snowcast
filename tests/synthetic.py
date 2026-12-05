"""Render the site from a fake forecast and fake terrain (no network). Run from repo root:
    python tests/synthetic.py
"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline"))
import config  # noqa: E402
import snowcast  # noqa: E402
import terrain  # noqa: E402

rng = np.random.default_rng(1)
# --- fake terrain: Alpine arc + rough valleys
lons, lats = terrain.grid()
LO, LA = np.meshgrid(lons, lats)
axis = 46.2 + 0.15 * (LO - 10) - 0.6 * np.exp(-((LO - 6.8) ** 2) / 1.5)
ridge = np.exp(-((LA - axis) ** 2) / 0.45) * (LO > 5.6) * (LO < 16)
noise = sum(np.sin(LO * f + p) * np.cos(LA * f * 1.3 + p) for f, p in
            ((9, 0.3), (23, 1.1), (51, 2.0), (97, 0.7))) / 4
dem = np.clip(250 + ridge * (2300 + 1100 * noise), 0, 4500)
dem[(LA < 44.3) & (LO > 7.6) & (LO < 10.5)] = -5  # Ligurian sea
dem[(LA < 45.7) & (LO > 12.3) & (LO < 13.6) & (LA > 44.0)] = -5  # Adriatic

# --- fake model fields at 0.1°
run = dt.datetime(2026, 12, 5, 0, tzinfo=dt.timezone.utc)
steps = snowcast.all_steps(run)
clat = np.arange(43.0, 49.01, 0.1)
clon = np.arange(4.5, 17.01, 0.1)
CO, CA = np.meshgrid(clon, clat)
zs = np.clip(200 + np.exp(-((CA - (46.2 + 0.15 * (CO - 10))) ** 2) / 0.6) * 1500 *
             (CO > 5.6) * (CO < 16), 0, None)
tp = np.zeros((len(steps), *CO.shape))
t850 = np.zeros_like(tp)
for k, s in enumerate(steps[1:], 1):
    cx = 5 + s / 24 * 1.1
    rate = np.exp(-((CO - cx) ** 2) / 2.5 - ((CA - 46) ** 2) / 4) * 0.004 * (1 + zs / 1500)
    tp[k] = tp[k - 1] + rate
    t850[k] = 273.15 + 2 - 5 * np.sin(s / 40) - (CA - 46) * 1.5
t850[0] = t850[1]
t2 = t850 + 0.0065 * (1500 - zs)
z850 = np.full_like(tp, 1500.0)
t700 = t850 - 10
z700 = np.full_like(tp, 3000.0)
sd = np.cumsum(np.ones_like(tp), 0) * 0 + (zs / 1500 * 0.15)[None]

dims = ("step", "latitude", "longitude")
coords = {"step": steps, "latitude": clat, "longitude": clon}
f = {k: xr.DataArray(v, dims=dims, coords=coords) for k, v in
     dict(tp=tp, t2=t2, t850=t850, t700=t700, z850=z850, z700=z700, sd=sd).items()}
f["zs"] = xr.DataArray(zs, dims=dims[1:], coords={"latitude": clat, "longitude": clon})

config.REGIONS = {k: config.REGIONS[k] for k in ("alps", "west")}
config.MAX_DAYS = 3
data = snowcast.compute(f, run, dem=(dem.astype(np.float32), lons, lats))
snowcast.build_site(data, run, "synthetic", ROOT / "site" / "data")
print("ok", [str(d) for d in data["days"]], "max fresh", [round(float(x.max())) for x in data["fresh"]])

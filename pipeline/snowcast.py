"""Daily snow forecast maps from ECMWF open data, downscaled onto ~500 m terrain.

How snow is worked out (per 6-hour slice of the forecast):
  1. total precipitation (tp) comes from the model grid (0.1°, ~9 km);
  2. the 0 °C level comes from the model temperature profile (2 m, 850 hPa, 700 hPa);
     the snow line sits SNOWLINE_BELOW_FREEZING metres below it;
  3. both are interpolated onto the fine terrain grid; precipitation gets a little extra where
     real peaks stick out above the smoothed model terrain;
  4. above the snow line it falls as snow (converted to cm with an elevation-dependent ratio),
     below it as rain.

Usage:
    python snowcast.py --out ../site/data      # download latest run and render
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import logging
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgb  # noqa: E402
from scipy.interpolate import RegularGridInterpolator  # noqa: E402

import config  # noqa: E402
import terrain  # noqa: E402

log = logging.getLogger("snowcast")
HERE = Path(__file__).parent
UTC = dt.timezone.utc
G = 9.80665

# --------------------------------------------------------------------------- download


def boundary_steps(run: dt.datetime) -> tuple[list[int], list[dt.date]]:
    """Steps (hours) at 00 UTC day boundaries; interval b[i]..b[i+1] is calendar day days[i]."""
    first = 0 if run.hour == 0 else 24 - run.hour
    b = [0] if first == 0 else [0, first]
    while len(b) - 1 < config.MAX_DAYS:
        b.append(b[-1] + 24)
    days = [(run + dt.timedelta(hours=s - 1)).date() for s in b[1:]]
    return b, days


def all_steps(run: dt.datetime) -> list[int]:
    b, _ = boundary_steps(run)
    steps = set(b)
    for a, c in zip(b, b[1:]):
        steps.update(range(a, c, config.STEP_HOURS))
    return sorted(steps)


def download(resol: str) -> tuple[dt.datetime, dict]:
    from ecmwf.opendata import Client

    client = Client(source=config.SOURCE, resol=resol)
    last = boundary_steps(dt.datetime(2000, 1, 1, tzinfo=UTC))[0][-1]
    run = client.latest(type="fc", stream="oper", param="tp", step=last).replace(tzinfo=UTC)
    steps = all_steps(run)
    common = dict(date=run.strftime("%Y%m%d"), time=run.hour, type="fc", stream="oper")
    log.info("Downloading %s run %s, %d steps", resol, run, len(steps))
    client.retrieve(**common, param=["tp", "sd", "2t"], step=steps, target="sfc.grib2")
    # the temperature profile is smooth: 0.25° is plenty and keeps the download small
    Client(source=config.SOURCE, resol="0p25").retrieve(
        **common, levtype="pl", levelist=[850, 700], param=["t", "gh"], step=steps, target="pl.grib2")
    client.retrieve(**common, param="z", step=0, target="orography.grib2")
    return run, {"sfc": Path("sfc.grib2"), "pl": Path("pl.grib2"), "oro": Path("orography.grib2")}


def normalise(ds):
    """Crop to CROP, -180..180 longitudes, ascending lat, step in whole hours."""
    if float(ds.longitude.max()) > 180:
        ds = ds.assign_coords(longitude=(((ds.longitude + 180) % 360) - 180)).sortby("longitude")
    if ds.latitude[0] > ds.latitude[-1]:
        ds = ds.sortby("latitude")
    lon0, lat0, lon1, lat1 = config.CROP
    ds = ds.sel(longitude=slice(lon0, lon1), latitude=slice(lat0, lat1))
    if "step" in ds.coords and np.issubdtype(ds.step.dtype, np.timedelta64):
        ds = ds.assign_coords(step=(ds.step / np.timedelta64(1, "h")).astype(int).values)
    return ds


def _open_all(path: Path) -> list:
    import cfgrib

    return [normalise(d) for d in cfgrib.open_datasets(str(path), backend_kwargs={"indexpath": ""})]


def load(files: dict) -> dict:
    """Model fields on the surface grid: tp, sd [m], t2, t850, t700 [K], z850, z700, zs [m]."""
    f = {}
    for d in _open_all(files["sfc"]):
        for src, dst in (("tp", "tp"), ("sd", "sd"), ("t2m", "t2")):
            if src in d:
                f[dst] = d[src]
    for d in _open_all(files["pl"]):
        for var in ("t", "gh"):
            if var in d and "isobaricInhPa" in d.coords:
                for lev in (850, 700):
                    f[f"{'t' if var == 't' else 'z'}{lev}"] = d[var].sel(isobaricInhPa=lev, drop=True)
    for d in _open_all(files["oro"]):
        if "z" in d:
            z = d["z"]
            f["zs"] = (z.isel(step=0) if "step" in z.dims else z) / G
    ref = f["tp"]
    for k in ("t850", "t700", "z850", "z700", "zs", "t2", "sd"):
        if k in f and (f[k].sizes["latitude"] != ref.sizes["latitude"] or
                       f[k].sizes["longitude"] != ref.sizes["longitude"]):
            f[k] = f[k].interp(latitude=ref.latitude, longitude=ref.longitude)
    return f


# --------------------------------------------------------------------------- physics


def freezing_level(zs, t2, z850, t850, z700, t700):
    """Height (m) of the lowest 0 °C crossing in a simple 3-point temperature profile."""
    t2, t850, t700 = t2 - 273.15, t850 - 273.15, t700 - 273.15
    lapse = 0.0065
    fl = zs + t2 / lapse  # all below freezing (or near-surface warm layer): extrapolate
    fl = np.where(t700 > 0, z700 + t700 / lapse, fl)
    above = z850 > zs
    zl = np.where(above, z850, zs)
    tl = np.where(above, t850, t2)
    cross2 = (tl > 0) & (t700 <= 0)
    fl = np.where(cross2, zl + tl / np.maximum(tl - t700, 1e-6) * (z700 - zl), fl)
    cross1 = above & (t2 > 0) & (t850 <= 0)
    fl = np.where(cross1, zs + t2 / np.maximum(t2 - t850, 1e-6) * (z850 - zs), fl)
    return fl


class Fine:
    """Interpolates coarse model fields onto the terrain grid."""

    def __init__(self, coarse_lat, coarse_lon, dem=None):
        self.clat, self.clon = np.asarray(coarse_lat), np.asarray(coarse_lon)
        if dem is None:
            dem = terrain.load()
        if dem is None:
            log.warning("No terrain file, using model terrain (run terrain.py for sharp maps)")
            r = 0.02
            self.lons = np.arange(self.clon[0], self.clon[-1], r)
            self.lats = np.arange(self.clat[0], self.clat[-1], r)
            self.dem = None
        else:
            self.dem, self.lons, self.lats = dem
        LA, LO = np.meshgrid(self.lats, self.lons, indexing="ij")
        self.pts = np.stack([LA.ravel(), LO.ravel()], axis=-1)
        self.shape = LA.shape

    def __call__(self, a):
        it = RegularGridInterpolator((self.clat, self.clon), np.asarray(a, dtype=np.float32),
                                     bounds_error=False, fill_value=None)
        return it(self.pts).reshape(self.shape).astype(np.float32)


def compute(f: dict, run: dt.datetime, dem=None, regional=None) -> dict:
    """Per day on the fine grid: fresh snow (cm), rain (mm), totals, snow depth (cm)."""
    b, days = boundary_steps(run)
    steps = all_steps(run)
    have = set(int(s) for s in f["tp"].step.values) | {0}
    fine = Fine(f["tp"].latitude.values, f["tp"].longitude.values, dem)
    zs_f = fine(f["zs"].values)
    z = fine.dem if fine.dem is not None else zs_f
    gain = np.clip(1 + config.OROGRAPHIC_GAIN * (z - zs_f) / 1000, 0.6, 1.8)
    if regional is None:
        regional = []
        if config.USE_REGIONAL_MODELS:
            import regional as reg
            regional = reg.fetch_all(run, steps, fine.lons, fine.lats)

    def best_precip(a, c, p_coarse):
        """Interval precipitation on the fine grid: highest-priority model that covers it."""
        base = fine(p_coarse) * gain
        out = np.zeros(fine.shape, np.float32)
        left = np.ones(fine.shape, np.float32)  # share not yet taken by a higher-priority model
        used = set()
        for src in regional:
            la, lc = a + src["offset"], c + src["offset"]
            if la < 0 or la not in src["tp"] or lc not in src["tp"]:
                continue
            w = src.get("weight", src["valid"].astype(np.float32)) * left
            if not (w > 0).any():
                continue
            out += w * np.clip(src["tp"][lc] - src["tp"][la], 0, None)
            left -= w
            used.add(src["name"])
        if (left > 0.001).any():
            used.add("ECMWF IFS")
        return out + left * base, used

    def tp(s):
        return np.zeros(f["tp"].shape[-2:], np.float32) if s == 0 and 0 not in f["tp"].step else \
            f["tp"].sel(step=s).values

    def fl(s):
        return freezing_level(f["zs"].values, *(f[k].sel(step=s).values for k in
                                                ("t2", "z850", "t850", "z700", "t700")))

    out = {"sources": [], "days": [], "fresh": [], "rain": [], "accum": [], "accum_rain": [], "depth": [],
           "lons": fine.lons, "lats": fine.lats, "dem": z}
    acc_snow = np.zeros(fine.shape, np.float32)
    acc_rain = np.zeros(fine.shape, np.float32)
    fl_cache = {}
    for i, day in enumerate(days):
        s0, s1 = b[i], b[i + 1]
        inner = [s for s in steps if s0 <= s <= s1]
        if any(s not in have for s in inner):
            log.warning("Steps missing for %s, stopping at %d days", day, i)
            break
        snow = np.zeros(fine.shape, np.float32)
        rain = np.zeros(fine.shape, np.float32)
        day_src = set()
        for a, c in zip(inner, inner[1:]):
            p = np.clip(tp(c) - tp(a), 0, None) * 1000.0  # mm
            pf, used = best_precip(a, c, p)
            day_src |= used
            if pf.max() < 0.05:
                continue
            for s in (a, c):
                if s not in fl_cache:
                    fl_cache[s] = fl(s)
            sl = fine((fl_cache[a] + fl_cache[c]) / 2) - config.SNOWLINE_BELOW_FREEZING
            frac = np.clip((z - (sl - config.SNOWLINE_WIDTH / 2)) / config.SNOWLINE_WIDTH, 0, 1)
            ratio = config.SNOW_RATIO + (config.SNOW_RATIO_HIGH - config.SNOW_RATIO) * \
                np.clip((z - sl) / 1500, 0, 1)
            snow += pf * frac * ratio / 10.0
            rain += pf * (1 - frac)
        acc_snow += snow
        acc_rain += rain
        out["days"].append(day)
        out["sources"].append(sorted(day_src, key=lambda n: (n.startswith("ECMWF"), n)))
        out["fresh"].append(snow)
        out["rain"].append(rain)
        out["accum"].append(acc_snow.copy())
        out["accum_rain"].append(acc_rain.copy())
        if "sd" in f:
            sd_cm = np.clip(f["sd"].sel(step=s1).values, 0, None) * 1000 / config.SNOWPACK_DENSITY * 100
            depth = fine(sd_cm) * np.clip(1 + 0.8 * (z - zs_f) / 1000, 0, 3)
            out["depth"].append(depth)
    if not out["depth"]:
        del out["depth"]
    return out


# --------------------------------------------------------------------------- rendering

SNOW_COLORS = ["#eef7a8", "#c8ec5a", "#8fd13f", "#3fb33c", "#1f8f3a", "#f2b233", "#ee7d1f",
               "#7fd3f0", "#2f9be0", "#1c57c4", "#5a2aa8", "#b42ac0", "#ff6ad5"]
SCALES = {
    "fresh": {"levels": [1, 3, 5, 10, 15, 20, 30, 40, 50, 70, 90, 120, 150],
              "title": "Fresh snow"},
    "accum": {"levels": [1, 5, 10, 20, 30, 50, 70, 90, 120, 150, 200, 250, 300],
              "title": "Fresh snow, total"},
    "depth": {"levels": [1, 10, 20, 30, 50, 75, 100, 125, 150, 200, 250, 300, 400],
              "title": "Snow depth"},
}
RAIN_LEVELS = [1, 3, 10, 25]
RAIN_ALPHA = [0.18, 0.32, 0.46, 0.6]
RAIN_RGB = np.array(to_rgb("#4c6a8f"))
LAND = np.array(to_rgb("#f3f2ee"))
SEA = np.array(to_rgb("#c9d6e2"))

_borders = None


def borders():
    global _borders
    if _borders is None:
        _borders = json.loads((HERE / "assets" / "borders.json").read_text())
    return _borders


def hillshade(dem, res_deg, lat_mid):
    dy = res_deg * 111_000
    dx = dy * np.cos(np.deg2rad(lat_mid))
    gy, gx = np.gradient(dem, dy, dx)
    slope = np.arctan(1.6 * np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    az, alt = np.deg2rad(315), np.deg2rad(40)
    # gy is d/d(lat) with ascending rows, so north is +y
    shade = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
    return np.clip(shade, 0, 1)


def compose(data, kind, i, sl):
    """RGB image for one map: relief, rain veil, snow colours."""
    dem = data["dem"][sl]
    lat_mid = float(np.mean(data["lats"][sl[0]]))
    res = float(data["lons"][1] - data["lons"][0])
    shade = hillshade(dem, res, lat_mid)
    light = (0.55 + 0.5 * shade)[..., None]
    sea = (dem <= 0)[..., None]
    rgb = np.where(sea, SEA, LAND * light)

    rain = data["accum_rain" if kind == "accum" else "rain"][i][sl] if kind != "depth" else None
    if rain is not None:
        alpha = np.zeros(dem.shape, np.float32)
        for lev, a in zip(RAIN_LEVELS, RAIN_ALPHA):
            alpha[rain >= lev] = a
        rgb = rgb * (1 - alpha[..., None]) + RAIN_RGB * alpha[..., None] * light

    val = data[kind][i][sl]
    levels = SCALES[kind]["levels"]
    idx = np.digitize(val, levels) - 1  # -1 = below first level
    cols = np.array([to_rgb(c) for c in SNOW_COLORS])
    snow = idx >= 0
    c = cols[np.clip(idx, 0, len(cols) - 1)]
    tint = (0.72 + 0.35 * shade)[..., None]
    rgb = np.where(snow[..., None] & ~sea, np.clip(c * tint, 0, 1), rgb)
    return np.clip(rgb, 0, 1)


def source_line(data, kind, i):
    days = range(0, i + 1) if kind == "accum" else [i]
    names = []
    for d in days:
        for n in data.get("sources", [[]] * (i + 1))[d]:
            if n not in names:
                names.append(n)
    names = names or ["ECMWF IFS"]
    data_txt = " + ".join(names)
    return f"{data_txt} (open data), downscaled · Terrain: Copernicus DEM"


def render(data, kind, i, region, subtitle, path):
    lon0, lat0, lon1, lat1 = region["bbox"]
    lons, lats = data["lons"], data["lats"]
    cs = slice(np.searchsorted(lons, lon0), np.searchsorted(lons, lon1))
    rs = slice(np.searchsorted(lats, lat0), np.searchsorted(lats, lat1))
    sl = (rs, cs)
    img = compose(data, kind, i, sl)

    aspect = 1 / np.cos(np.deg2rad((lat0 + lat1) / 2))
    w = 10.0
    map_h = w * (lat1 - lat0) / (lon1 - lon0) * aspect
    foot = 1.3
    fig = plt.figure(figsize=(w, map_h + foot), dpi=170)
    ax = fig.add_axes([0, foot / (map_h + foot), 1, map_h / (map_h + foot)])
    ax.imshow(img, origin="lower", extent=(lons[cs][0], lons[cs][-1], lats[rs][0], lats[rs][-1]),
              interpolation="bilinear", aspect="auto")
    b = borders()
    for line in b["coast"]:
        xs, ys = zip(*line)
        ax.plot(xs, ys, color="#6d7a86", lw=0.6)
    for line in b["borders"]:
        xs, ys = zip(*line)
        ax.plot(xs, ys, color="#3a3a3a", lw=0.9, ls=(0, (5, 2)), alpha=0.8)
    small = (lon1 - lon0) < 6
    halo = [matplotlib.patheffects.withStroke(linewidth=2.4, foreground="white")]
    for name, x, y in config.PLACES:
        if not small and name not in config.OVERVIEW_PLACES:
            continue
        if lon0 < x < lon1 and lat0 < y < lat1:
            ax.plot(x, y, "o", ms=3.5 if small else 3, color="#111", mec="white", mew=0.7)
            ax.annotate(name, (x, y), xytext=(4, 3), textcoords="offset points",
                        fontsize=10 if small else 8.5, color="#111", path_effects=halo)
    ax.set_xlim(lon0, lon1)
    ax.set_ylim(lat0, lat1)
    ax.set_axis_off()

    sc = SCALES[kind]
    cmap = ListedColormap(SNOW_COLORS)
    norm = BoundaryNorm(sc["levels"] + [sc["levels"][-1] * 1.5], cmap.N)
    lax = fig.add_axes([0.03, 0.42 / (map_h + foot), 0.6, 0.26 / (map_h + foot)])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=lax,
                      orientation="horizontal", spacing="uniform")
    cb.set_ticks(sc["levels"])
    cb.ax.tick_params(labelsize=8, length=0)
    cb.outline.set_visible(False)
    fig.text(0.03, (foot - 0.28) / (map_h + foot), f"{sc['title']} (cm) · {subtitle}",
             fontsize=10.5, color="#222", va="center")
    if kind != "depth":
        rx = 0.68
        fig.text(rx, 0.55 / (map_h + foot), "Rain", fontsize=9, color="#222", va="center")
        for k, (lev, a) in enumerate(zip(RAIN_LEVELS, RAIN_ALPHA)):
            col = LAND * (1 - a) + RAIN_RGB * a
            fig.patches.append(plt.Rectangle((rx + 0.045 + k * 0.05, 0.42 / (map_h + foot)), 0.048,
                                             0.26 / (map_h + foot), transform=fig.transFigure,
                                             facecolor=col, edgecolor="none"))
            fig.text(rx + 0.045 + k * 0.05, 0.3 / (map_h + foot), f"{lev}", fontsize=7.5,
                     color="#333", va="top")
        fig.text(rx + 0.25, 0.3 / (map_h + foot), "mm", fontsize=7.5, color="#333", va="top")
    fig.text(0.97, 0.1 / (map_h + foot),
             source_line(data, kind, i),
             fontsize=6, color="#888", ha="right")
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", facecolor="white")
    plt.close(fig)
    from PIL import Image

    Image.open(buf).convert("RGB").save(path, "WEBP", quality=82, method=4)


def thumbnail(data, kind, i, region, path, width=200):
    """Small map without labels or legend, for the day picker."""
    from PIL import Image

    lon0, lat0, lon1, lat1 = region["bbox"]
    lons, lats = data["lons"], data["lats"]
    sl = (slice(np.searchsorted(lats, lat0), np.searchsorted(lats, lat1)),
          slice(np.searchsorted(lons, lon0), np.searchsorted(lons, lon1)))
    img = np.flipud(compose(data, kind, i, sl))  # north up
    aspect = 1 / np.cos(np.deg2rad((lat0 + lat1) / 2))
    height = int(round(width * (lat1 - lat0) / (lon1 - lon0) * aspect))
    im = Image.fromarray((img * 255).astype(np.uint8)).resize((width, height), Image.LANCZOS)
    path.parent.mkdir(parents=True, exist_ok=True)
    im.save(path, "WEBP", quality=72, method=4)


def build_site(data: dict, run: dt.datetime, resol: str, out: Path):
    tmp = out.with_name(out.name + ".tmp")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    first_day = data["days"][0]
    kinds = [k for k in ("fresh", "accum", "depth") if data.get(k)]
    for key, region in config.REGIONS.items():
        for i, day in enumerate(data["days"]):
            for kind in kinds:
                if kind == "accum":
                    sub = f"{first_day:%d %b} – {day:%a %d %b}"
                else:
                    sub = day.strftime("%a %d %b")
                hours = (dt.datetime.combine(day, dt.time(), UTC) + dt.timedelta(days=1) - run)
                sub += f"  ·  run {run:%d %b %Hz} +{int(hours.total_seconds() // 3600)}h"
                render(data, kind, i, region, sub, tmp / key / f"{kind}_{i:02d}.webp")
                thumbnail(data, kind, i, region, tmp / key / f"t_{kind}_{i:02d}.webp")
        log.info("Rendered region %s", key)
    index = {
        "run": run.isoformat(),
        "resolution": resol,
        "generated": dt.datetime.now(UTC).isoformat(timespec="minutes"),
        "days": [d.isoformat() for d in data["days"]],
        "kinds": kinds,
        "ext": "webp",
        "thumbs": True,
        "sources": data.get("sources", []),
        "regions": [{"key": k, "name": r["name"]} for k, r in config.REGIONS.items()],
    }
    (tmp / "index.json").write_text(json.dumps(index, indent=1))
    if out.exists():
        shutil.rmtree(out)
    tmp.rename(out)


# --------------------------------------------------------------------------- main


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=HERE.parent / "site" / "data")
    p.add_argument("--resol", default=config.RESOLUTION)
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    resol = a.resol
    try:
        run, files = download(resol)
    except Exception as e:  # e.g. 0p1 not out yet
        log.warning("%s download failed (%s), falling back to %s", resol, e, config.FALLBACK_RESOLUTION)
        resol = config.FALLBACK_RESOLUTION
        run, files = download(resol)
    data = compute(load(files), run)
    if not data["days"]:
        raise SystemExit("No forecast days could be computed")
    build_site(data, run, resol, a.out)
    log.info("Done: %d days, run %s", len(data["days"]), run)


if __name__ == "__main__":
    main()

"""Daily snow forecast maps from ECMWF open data.

Usage:
    python snowcast.py --out ../site/data            # download latest run and render
    python snowcast.py --grib file.grib2 --run 2026-12-05T00 --out ...   # render a local file
"""
from __future__ import annotations

import argparse
import datetime as dt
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
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402

import config  # noqa: E402

log = logging.getLogger("snowcast")
HERE = Path(__file__).parent
UTC = dt.timezone.utc

# --------------------------------------------------------------------------- download


def find_run(client, max_age_runs: int = 4) -> dt.datetime:
    """Latest 00z/12z run for which the sf field up to the last needed step exists."""
    last_step = 24 * config.MAX_DAYS
    latest = client.latest(type="fc", stream="oper", param="sf", step=last_step)
    return latest.replace(tzinfo=UTC)


def daily_steps(run: dt.datetime) -> tuple[list[int], list[dt.date]]:
    """Forecast steps (hours) that fall on 00 UTC day boundaries, plus the day each interval ends.

    Returns steps [s0, s1, ...] where s0 is the analysis/first boundary and the interval
    s[i-1] -> s[i] is calendar day days[i-1] (UTC).
    """
    first = 0 if run.hour == 0 else 24 - run.hour  # next 00 UTC
    steps = [0] if first == 0 else [0, first]
    while len(steps) - 1 < config.MAX_DAYS:
        steps.append(steps[-1] + 24)
    days = [(run + dt.timedelta(hours=s - 1)).date() for s in steps[1:]]
    return steps, days


def download(target: Path, resol: str) -> tuple[dt.datetime, Path]:
    from ecmwf.opendata import Client

    client = Client(source=config.SOURCE, resol=resol)
    run = find_run(client)
    steps, _ = daily_steps(run)
    steps = [s for s in steps if s > 0]
    log.info("Downloading %s run %s, steps %s", resol, run, steps)
    client.retrieve(
        date=run.strftime("%Y%m%d"),
        time=run.hour,
        type="fc",
        stream="oper",
        param=["sf", "sd"],
        step=steps,
        target=str(target),
    )
    try:  # terrain height for contour lines; optional
        client.retrieve(date=run.strftime("%Y%m%d"), time=run.hour, type="fc", stream="oper",
                        param="z", step=0, target="orography.grib2")
    except Exception as e:
        log.info("No orography (%s), maps will have no terrain lines", e)
    return run, target


def load_orography(path: Path):
    if not path.exists():
        return None
    try:
        ds = normalise(xr.open_dataset(path, engine="cfgrib", backend_kwargs={"indexpath": ""}))
        z = ds["z"]
        if "step" in z.dims:
            z = z.isel(step=0)
        return z / 9.80665  # geopotential -> metres
    except Exception as e:
        log.info("Could not read orography: %s", e)
        return None


# --------------------------------------------------------------------------- processing


def load(grib: Path) -> xr.Dataset:
    ds = xr.open_dataset(grib, engine="cfgrib", backend_kwargs={"indexpath": ""})
    return normalise(ds)


def normalise(ds: xr.Dataset) -> xr.Dataset:
    """Crop to CROP, ensure -180..180 longitudes, ascending lat, step in whole hours."""
    if float(ds.longitude.max()) > 180:
        ds = ds.assign_coords(longitude=(((ds.longitude + 180) % 360) - 180)).sortby("longitude")
    if ds.latitude[0] > ds.latitude[-1]:
        ds = ds.sortby("latitude")
    lon0, lat0, lon1, lat1 = config.CROP
    ds = ds.sel(longitude=slice(lon0, lon1), latitude=slice(lat0, lat1))
    if "step" in ds.coords and np.issubdtype(ds.step.dtype, np.timedelta64):
        hours = (ds.step / np.timedelta64(1, "h")).astype(int).values
        ds = ds.assign_coords(step=hours)
    return ds


def compute(ds: xr.Dataset, run: dt.datetime) -> dict:
    """Fresh snow per day, accumulated fresh snow, and snow depth, all in cm."""
    steps, days = daily_steps(run)
    cm_per_m_we = 100.0 * config.SNOW_RATIO  # 1 m water -> 100*ratio cm snow

    def sf_at(step: int):
        if step == 0:
            return xr.zeros_like(ds.sf.isel(step=0))
        return ds.sf.sel(step=step)

    available = set(int(s) for s in ds.step.values)
    out = {"days": [], "fresh": [], "accum": [], "depth": []}
    for i, day in enumerate(days):
        s0, s1 = steps[i], steps[i + 1]
        if s1 not in available or (s0 and s0 not in available):
            log.warning("Step %s missing, stopping at %d days", s1, i)
            break
        fresh = (sf_at(s1) - sf_at(s0)).clip(min=0) * cm_per_m_we
        accum = sf_at(s1).clip(min=0) * cm_per_m_we
        out["days"].append(day)
        out["fresh"].append(fresh)
        out["accum"].append(accum)
        if "sd" in ds:
            depth = ds.sd.sel(step=s1).clip(min=0) * 1000.0 / config.SNOWPACK_DENSITY * 100.0
            out["depth"].append(depth)
    return out


# --------------------------------------------------------------------------- rendering

SCALES = {
    "fresh": {
        "levels": [1, 5, 10, 20, 30, 50, 75, 100, 150],
        "colors": ["#d6ecff", "#a8d4fb", "#72b5f2", "#3f8fe0", "#2563c6",
                   "#5b3fb8", "#8e2fa8", "#c22a85", "#e8486a", "#ff8c5a"],
        "title": "Fresh snow",
    },
    "accum": {
        "levels": [1, 5, 10, 20, 40, 60, 100, 150, 200, 300],
        "colors": ["#d6ecff", "#a8d4fb", "#72b5f2", "#3f8fe0", "#2563c6", "#5b3fb8",
                   "#8e2fa8", "#c22a85", "#e8486a", "#ff8c5a", "#ffc46b"],
        "title": "Fresh snow, total",
    },
    "depth": {
        "levels": [1, 10, 25, 50, 75, 100, 150, 200, 300, 400],
        "colors": ["#e6f2ff", "#c3dffb", "#94c4f3", "#5fa3e6", "#3480d4", "#2a5fb5",
                   "#4b3d9e", "#7a2e94", "#a8287a", "#d23c5c", "#f2774a"],
        "title": "Snow depth",
    },
}

_borders = None


def borders():
    global _borders
    if _borders is None:
        _borders = json.loads((HERE / "assets" / "borders.json").read_text())
    return _borders


def render(field: xr.DataArray, kind: str, region: dict, subtitle: str, path: Path, orography=None):
    sc = SCALES[kind]
    lon0, lat0, lon1, lat1 = region["bbox"]
    da = field.sel(longitude=slice(lon0 - 0.3, lon1 + 0.3), latitude=slice(lat0 - 0.3, lat1 + 0.3))
    fine = 0.02 if (lon1 - lon0) < 6 else 0.04
    da = da.interp(longitude=np.arange(lon0 - 0.1, lon1 + 0.1, fine),
                   latitude=np.arange(lat0 - 0.1, lat1 + 0.1, fine), method="linear")

    cmap = ListedColormap(sc["colors"])
    cmap.set_under((1, 1, 1, 0))
    norm = BoundaryNorm(sc["levels"], cmap.N, extend="max")

    aspect = 1 / np.cos(np.deg2rad((lat0 + lat1) / 2))
    w = 7.2
    map_h = w * (lat1 - lat0) / (lon1 - lon0) * aspect
    fig = plt.figure(figsize=(w, map_h + 1.6), dpi=150)
    ax = fig.add_axes([0, 1.6 / (map_h + 1.6), 1, map_h / (map_h + 1.6)])
    ax.set_facecolor("#f4f1ea")
    ax.pcolormesh(da.longitude, da.latitude, da.values, cmap=cmap, norm=norm,
                  shading="nearest", rasterized=True)
    if orography is not None:
        oro = orography.sel(longitude=slice(lon0 - 0.3, lon1 + 0.3), latitude=slice(lat0 - 0.3, lat1 + 0.3))
        ax.contour(oro.longitude, oro.latitude, oro.values, levels=[1000, 2000, 3000],
                   colors="#5a5a5a", linewidths=[0.3, 0.5, 0.7], alpha=0.55)
    b = borders()
    for line in b["coast"]:
        xs, ys = zip(*line)
        ax.plot(xs, ys, color="#6d7a86", lw=0.8)
    for line in b["borders"]:
        xs, ys = zip(*line)
        ax.plot(xs, ys, color="#333", lw=1.0, ls=(0, (4, 2)))
    small = (lon1 - lon0) < 6
    for name, x, y in config.PLACES:
        if not small and name not in config.OVERVIEW_PLACES:
            continue
        if lon0 < x < lon1 and lat0 < y < lat1:
            ax.plot(x, y, "o", ms=4 if small else 3, color="#111", mec="white", mew=0.8)
            ax.annotate(name, (x, y), xytext=(4, 3), textcoords="offset points",
                        fontsize=10 if small else 8, color="#111",
                        path_effects=[matplotlib.patheffects.withStroke(linewidth=2.5, foreground="white")])
    ax.set_xlim(lon0, lon1)
    ax.set_ylim(lat0, lat1)
    ax.set_aspect(aspect)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)

    # legend strip
    lax = fig.add_axes([0.04, 0.62 / (map_h + 1.6), 0.9, 0.3 / (map_h + 1.6)])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=lax,
                      orientation="horizontal", spacing="uniform", extend="max")
    cb.set_ticks(sc["levels"])
    cb.ax.tick_params(labelsize=9)
    cb.outline.set_visible(False)
    fig.text(0.04, (1.6 - 0.35) / (map_h + 1.6), f"{sc['title']} (cm) · {subtitle}",
             fontsize=10, color="#222", va="center")
    fig.text(0.96, 0.12 / (map_h + 1.6), "Data: ECMWF open data (CC-BY-4.0)",
             fontsize=6, color="#888", ha="right")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="png", facecolor="white")
    plt.close(fig)


def build_site(data: dict, run: dt.datetime, resol: str, out: Path):
    tmp = out.with_name(out.name + ".tmp")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    first_day = data["days"][0]
    kinds = [k for k in ("fresh", "accum", "depth") if data[k]]
    for key, region in config.REGIONS.items():
        for i, day in enumerate(data["days"]):
            for kind in kinds:
                if kind == "fresh":
                    sub = day.strftime("%a %d %b")
                elif kind == "accum":
                    sub = f"{first_day:%d %b} – {day:%a %d %b}"
                else:
                    sub = f"{day:%a %d %b}"
                sub += f"  ·  ECMWF {run:%d %b %Hz}"
                render(data[kind][i], kind, region, sub, tmp / key / f"{kind}_{i:02d}.png", data.get("orography"))
        log.info("Rendered region %s", key)
    index = {
        "run": run.isoformat(),
        "resolution": resol,
        "generated": dt.datetime.now(UTC).isoformat(timespec="minutes"),
        "days": [d.isoformat() for d in data["days"]],
        "kinds": kinds,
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
    p.add_argument("--grib", type=Path, help="use a local GRIB file instead of downloading")
    p.add_argument("--run", help="run time of the local GRIB, e.g. 2026-12-05T00")
    p.add_argument("--resol", default=config.RESOLUTION)
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")

    if a.grib:
        run = dt.datetime.fromisoformat(a.run).replace(tzinfo=UTC)
        grib, resol = a.grib, a.resol
    else:
        target = Path("forecast.grib2")
        resol = a.resol
        try:
            run, grib = download(target, resol)
        except Exception as e:  # e.g. 0p1 not out yet
            log.warning("%s download failed (%s), falling back to %s", resol, e, config.FALLBACK_RESOLUTION)
            resol = config.FALLBACK_RESOLUTION
            run, grib = download(target, resol)

    ds = load(grib)
    data = compute(ds, run)
    data["orography"] = load_orography(Path("orography.grib2"))
    if not data["days"]:
        raise SystemExit("No forecast days could be computed")
    build_site(data, run, resol, a.out)
    log.info("Done: %d days, run %s", len(data["days"]), run)


if __name__ == "__main__":
    main()

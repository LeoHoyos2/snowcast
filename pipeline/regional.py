"""High-resolution Alpine models (MeteoSwiss ICON-CH1 / ICON-CH2) for the first days.

Only total precipitation is taken from these models; the snow line still comes from ECMWF, so
every day is processed and drawn the same way. Anything that fails here is logged and skipped:
the maps then simply use ECMWF alone.

Data: MeteoSwiss Open Government Data (https://opendatadocs.meteoswiss.ch), fetched straight from
the STAC catalogue and decoded with plain ecCodes (no special GRIB definitions needed: we only use
the raw values, and recognise the cell coordinates by their value ranges).
"""
from __future__ import annotations

import datetime as dt
import logging
import tempfile
from pathlib import Path

import numpy as np

log = logging.getLogger("snowcast.regional")
UTC = dt.timezone.utc
STAC = "https://data.geo.admin.ch/api/stac/v1"

# Highest priority first
MODELS = [
    {"key": "icon-ch1", "name": "MeteoSwiss ICON-CH1", "collection": "ch.meteoschweiz.ogd-forecasting-icon-ch1",
     "every": 3, "length": 33, "delay": 2.5},
    {"key": "icon-ch2", "name": "MeteoSwiss ICON-CH2", "collection": "ch.meteoschweiz.ogd-forecasting-icon-ch2",
     "every": 6, "length": 120, "delay": 4.0},
]
MAX_DIST_DEG = 0.06  # fine-grid points farther than this from a model cell are outside its domain
EDGE_SKIP = 0.25     # degrees next to the domain edge that are ignored
EDGE_BLEND = 0.5     # degrees over which the model fades in after that
_tmp = Path(tempfile.mkdtemp(prefix="iconch-"))


# --------------------------------------------------------------------------- catalogue + download

def _session():
    import requests

    s = requests.Session()
    s.headers["User-Agent"] = "snowcast (personal snow map)"
    return s


def _horizon(h: int) -> str:
    return f"P{h // 24}DT{h % 24:02d}H00M00S"


def _find(sess, collection, run, lead_h, variable="TOT_PREC") -> str | None:
    """Pre-signed download URL of one field, or None when it is not published."""
    body = {
        "collections": [collection],
        "forecast:reference_datetime": run.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "forecast:variable": variable,
        "forecast:perturbed": False,
        "forecast:horizon": _horizon(lead_h),
    }
    r = sess.post(f"{STAC}/search", json=body, timeout=60)
    r.raise_for_status()
    for feat in r.json().get("features", []):
        for asset in feat.get("assets", {}).values():
            if asset.get("href"):
                return asset["href"]
    return None


def _download(sess, url, name) -> Path:
    path = _tmp / name
    with sess.get(url, timeout=180, stream=True) as r:
        r.raise_for_status()
        with open(path, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    return path


def _constants_url(sess, collection) -> str:
    r = sess.get(f"{STAC}/collections/{collection}/assets", timeout=60)
    r.raise_for_status()
    js = r.json()
    assets = js.get("assets", js)
    items = assets.items() if isinstance(assets, dict) else ((a.get("id", ""), a) for a in assets)
    for key, a in items:
        if "horizontal_constants" in str(key) or "horizontal_constants" in str(a.get("href", "")):
            return a["href"]
    raise RuntimeError("no horizontal_constants asset in the catalogue")


# --------------------------------------------------------------------------- GRIB decoding

def _messages(path: Path):
    """(values, info) for every GRIB message, using only standard ecCodes keys."""
    import eccodes

    out = []
    with open(path, "rb") as f:
        while True:
            gid = eccodes.codes_grib_new_from_file(f)
            if gid is None:
                break
            try:
                vals = eccodes.codes_get_values(gid).astype(np.float64)
                info = {}
                for k in ("shortName", "discipline", "parameterCategory", "parameterNumber"):
                    try:
                        info[k] = eccodes.codes_get(gid, k)
                    except Exception:
                        pass
                out.append((vals, info))
            finally:
                eccodes.codes_release(gid)
    return out


def _field(path: Path) -> np.ndarray:
    msgs = _messages(path)
    if not msgs:
        raise RuntimeError(f"no GRIB messages in {path.name}")
    return msgs[0][0]


def _cell_coords(path: Path, ncells: int):
    """Cell-centre lon/lat in degrees from the horizontal-constants file.

    CLAT/CLON are WMO GRIB2 parameters discipline 0, category 191, numbers 1 (latitude) and
    2 (longitude), so standard ecCodes finds them without the COSMO definitions.
    """
    msgs = [(v, i) for v, i in _messages(path) if v.size == ncells]
    desc = [(i.get("shortName"), i.get("discipline"), i.get("parameterCategory"), i.get("parameterNumber"),
             round(float(np.nanmin(v)), 3), round(float(np.nanmax(v)), 3)) for v, i in msgs]
    log.info("horizontal constants: %s", desc)

    def pick(num, name):
        for v, i in msgs:
            if str(i.get("shortName", "")).upper() == name:
                return v
        for v, i in msgs:
            if (i.get("discipline"), i.get("parameterCategory"), i.get("parameterNumber")) == (0, 191, num):
                return v
        return None

    lat, lon = pick(1, "CLAT"), pick(2, "CLON")
    if lat is None or lon is None:
        raise RuntimeError(f"could not identify CLAT/CLON among {desc}")
    if np.nanmax(np.abs(lat)) < 3.2:  # radians
        lat, lon = np.rad2deg(lat), np.rad2deg(lon)
    log.info("cells: lat %.2f..%.2f, lon %.2f..%.2f", np.nanmin(lat), np.nanmax(lat), np.nanmin(lon), np.nanmax(lon))
    return lon, lat


# --------------------------------------------------------------------------- per model

def fetch(sess, model: dict, ecmwf_run: dt.datetime, steps: list[int], fine_lons, fine_lats) -> dict | None:
    """Accumulated precipitation (mm) of the newest usable run, mapped onto the fine grid.

    Returns {"name", "offset", "tp": {lead_hour: fine 2-D array}, "valid": 2-D bool} where
    lead = ecmwf_step + offset, or None when nothing could be fetched.
    """
    now = dt.datetime.now(UTC)
    newest = (now - dt.timedelta(hours=model["delay"])).replace(minute=0, second=0, microsecond=0)
    newest -= dt.timedelta(hours=newest.hour % model["every"])
    for back in range(4):
        run = newest - dt.timedelta(hours=back * model["every"])
        offset = int((ecmwf_run - run).total_seconds() // 3600)  # ecmwf step + offset = lead
        leads = sorted({s + offset for s in steps if 0 <= s + offset <= model["length"]})
        if len(leads) < 2:
            continue
        url = _find(sess, model["collection"], run, leads[-1])
        if not url:
            log.info("%s run %s not (fully) published yet", model["key"], run)
            continue
        return _build(sess, model, run, offset, leads, url, fine_lons, fine_lats)
    return None


def _build(sess, model, run, offset, leads, last_url, fine_lons, fine_lats):
    from scipy.spatial import cKDTree

    tag = f"{model['key']}-{run:%Y%m%d%H}"
    last = _field(_download(sess, last_url, f"{tag}-{leads[-1]}.grib2"))
    lon, lat = _cell_coords(_download(sess, _constants_url(sess, model["collection"]), f"{model['key']}-hc.grib2"),
                            last.size)
    lon0, lon1 = fine_lons[0] - 0.2, fine_lons[-1] + 0.2
    lat0, lat1 = fine_lats[0] - 0.2, fine_lats[-1] + 0.2
    keep = (lon > lon0) & (lon < lon1) & (lat > lat0) & (lat < lat1)
    if keep.sum() < 1000:
        raise RuntimeError(f"only {keep.sum()} cells inside the map area")
    k = np.cos(np.deg2rad(46.0))
    tree = cKDTree(np.stack([lon[keep] * k, lat[keep]], axis=-1))
    LA, LO = np.meshgrid(fine_lats, fine_lons, indexing="ij")
    dist, idx = tree.query(np.stack([LO.ravel() * k, LA.ravel()], axis=-1), workers=-1)
    valid = (dist < MAX_DIST_DEG).reshape(LA.shape)
    idx = idx.reshape(LA.shape)
    # Fade out towards the domain edge (the boundary zone of a regional model is unreliable):
    # weight 0 within EDGE_SKIP of the edge, rising to 1 over EDGE_BLEND further inside.
    from scipy.ndimage import distance_transform_edt
    res = float(fine_lons[1] - fine_lons[0])
    inside = distance_transform_edt(valid) * res  # degrees to the nearest point outside
    weight = np.clip((inside - EDGE_SKIP) / EDGE_BLEND, 0, 1).astype(np.float32)

    def to_fine(v):
        if v.size != keep.size:
            raise RuntimeError(f"field size {v.size} != grid size {keep.size}")
        return np.clip(np.nan_to_num(v[keep][idx]), 0, None).astype(np.float32)

    tp = {leads[-1]: to_fine(last)}
    for h in leads[:-1]:
        if h == 0:
            tp[h] = np.zeros(LA.shape, np.float32)
            continue
        url = _find(sess, model["collection"], run, h)
        if not url:
            raise RuntimeError(f"lead {h} h missing")
        tp[h] = to_fine(_field(_download(sess, url, f"{tag}-{h}.grib2")))
    if valid.mean() < 0.15:
        raise RuntimeError(f"only {100 * valid.mean():.0f}% of the map covered, coordinates look wrong")
    mx = max(float(a.max()) for a in tp.values())
    log.info("%s run %s: %d cells, %.0f%% of the map covered, leads %s, max %.0f mm",
             model["key"], run, keep.sum(), 100 * valid.mean(), leads, mx)
    return {"name": model["name"], "run": run, "offset": offset, "tp": tp, "valid": weight > 0,
            "weight": weight}


def fetch_all(ecmwf_run, steps, fine_lons, fine_lats) -> list[dict]:
    out = []
    try:
        sess = _session()
    except Exception as e:
        log.warning("regional models skipped: %s", e)
        return out
    for m in MODELS:
        try:
            src = fetch(sess, m, ecmwf_run, steps, fine_lons, fine_lats)
        except Exception as e:
            import traceback
            log.warning("%s skipped: %s\n%s", m["key"], e, traceback.format_exc()[-1500:])
            src = None
        if src:
            out.append(src)
    return out

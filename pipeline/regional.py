"""High-resolution Alpine models (MeteoSwiss ICON-CH1 / ICON-CH2) for the first days.

Only total precipitation is taken from these models; the snow line still comes from ECMWF, so
every day is processed and drawn the same way. Anything that fails here is logged and skipped:
the maps then simply use ECMWF alone.

Data: MeteoSwiss Open Government Data (https://opendatadocs.meteoswiss.ch), read with meteodatalab.
"""
from __future__ import annotations

import datetime as dt
import logging

import numpy as np

log = logging.getLogger("snowcast.regional")
UTC = dt.timezone.utc

# Highest priority first
MODELS = [
    {"key": "icon-ch1", "name": "MeteoSwiss ICON-CH1", "collection": "ogd-forecasting-icon-ch1",
     "every": 3, "length": 33, "delay": 2.5},
    {"key": "icon-ch2", "name": "MeteoSwiss ICON-CH2", "collection": "ogd-forecasting-icon-ch2",
     "every": 6, "length": 120, "delay": 4.0},
]
MAX_DIST_DEG = 0.06  # fine-grid points farther than this from a model cell are outside its domain


def _lead(h: int) -> str:
    return f"P{h // 24}DT{h % 24}H"


def _get(collection, ref_time, lead_h):
    from meteodatalab import ogd_api

    last_err = None
    for rt in (ref_time, ref_time.strftime("%Y-%m-%dT%H:%M:%SZ")):
        try:
            req = ogd_api.Request(collection=collection, variable="TOT_PREC", ref_time=rt,
                                  perturbed=False, lead_time=_lead(lead_h))
            return ogd_api.get_from_ogd(req)
        except (TypeError, ValueError) as e:  # older/newer API wants a string
            last_err = e
    raise last_err


def _coords(da):
    """1-D cell longitude/latitude in degrees, whatever meteodatalab calls them."""
    names = list(da.coords)
    lon = next((da.coords[n] for n in ("lon", "longitude", "clon") if n in da.coords), None)
    lat = next((da.coords[n] for n in ("lat", "latitude", "clat") if n in da.coords), None)
    if lon is None or lat is None:
        raise RuntimeError(f"no lon/lat coordinates in {names}")
    lon, lat = np.asarray(lon, float).ravel(), np.asarray(lat, float).ravel()
    if np.nanmax(np.abs(lat)) < 3.2:  # radians
        lon, lat = np.rad2deg(lon), np.rad2deg(lat)
    return lon, lat


def _values(da):
    return np.asarray(da.squeeze().values, dtype=np.float32).ravel()


def fetch(model: dict, ecmwf_run: dt.datetime, steps: list[int], fine_lons, fine_lats) -> dict | None:
    """Accumulated precipitation (mm) of the newest usable run, mapped onto the fine grid.

    Returns {"name", "offset", "tp": {lead_hour: fine 2-D array}, "valid": 2-D bool} where
    lead = ecmwf_step + offset, or None when nothing could be fetched.
    """
    now = dt.datetime.now(UTC)
    newest = now - dt.timedelta(hours=model["delay"])
    newest = newest.replace(minute=0, second=0, microsecond=0)
    newest -= dt.timedelta(hours=newest.hour % model["every"])
    for back in range(4):
        run = newest - dt.timedelta(hours=back * model["every"])
        offset = int((ecmwf_run - run).total_seconds() // 3600)  # ecmwf step + offset = lead
        leads = sorted({s + offset for s in steps if 0 <= s + offset <= model["length"]})
        if len(leads) < 2:
            continue
        try:
            last = _get(model["collection"], run, leads[-1])
        except Exception as e:  # run not (fully) published yet
            log.info("%s %s not available (%s: %s)", model["key"], run, type(e).__name__, str(e)[:160])
            if back == 0:
                import traceback
                log.info("details:\n%s", traceback.format_exc()[-2500:])
            continue
        try:
            return _build(model, run, offset, leads, last, fine_lons, fine_lats)
        except Exception as e:
            log.warning("%s %s failed: %s", model["key"], run, e)
            return None
    return None


def _build(model, run, offset, leads, last, fine_lons, fine_lats):
    from scipy.spatial import cKDTree

    lon, lat = _coords(last)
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
    log.info("%s run %s: %d cells, %.0f%% of the map covered, leads %s",
             model["key"], run, keep.sum(), 100 * valid.mean(), leads)

    def to_fine(da):
        v = _values(da)
        if v.size != keep.size:
            raise RuntimeError(f"field size {v.size} != grid size {keep.size}")
        return np.clip(v[keep][idx], 0, None)

    tp = {leads[-1]: to_fine(last)}
    for h in leads[:-1]:
        tp[h] = np.zeros(LA.shape, np.float32) if h == 0 else to_fine(_get(model["collection"], run, h))
    return {"name": model["name"], "run": run, "offset": offset, "tp": tp, "valid": valid}


def _cosmo_definitions():
    """Put the COSMO GRIB definitions in front (ICON-CH fields need them). Returns a restore fn."""
    try:
        import eccodes
        import eccodes_cosmo_resources

        orig = eccodes.codes_definition_path()
        eccodes.codes_set_definitions_path(eccodes_cosmo_resources.get_definitions_path() + ":" + orig)
        log.info("COSMO GRIB definitions enabled")
        return lambda: eccodes.codes_set_definitions_path(orig)
    except Exception as e:
        log.info("COSMO GRIB definitions not available (%s)", e)
        return lambda: None


def fetch_all(ecmwf_run, steps, fine_lons, fine_lats) -> list[dict]:
    out = []
    restore = _cosmo_definitions()
    try:
        out = _fetch_models(ecmwf_run, steps, fine_lons, fine_lats)
    finally:
        restore()  # ECMWF fields are decoded with the standard definitions
    return out


def _fetch_models(ecmwf_run, steps, fine_lons, fine_lats) -> list[dict]:
    out = []
    for m in MODELS:
        try:
            src = fetch(m, ecmwf_run, steps, fine_lons, fine_lats)
        except Exception as e:
            log.warning("%s skipped: %s", m["key"], e)
            src = None
        if src:
            out.append(src)
    return out

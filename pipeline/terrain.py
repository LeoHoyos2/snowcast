"""Build the high-resolution terrain grid (assets/dem.npz) from Copernicus GLO-90.

Runs once in GitHub Actions (the result is cached). Tiles are public on AWS:
https://registry.opendata.aws/copernicus-dem/  (© DLR e.V. 2010-2014 and © Airbus 2014-2018,
provided under COPERNICUS by the European Union and ESA)

    python terrain.py            # writes assets/dem.npz
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

import config

log = logging.getLogger("terrain")
OUT = Path(__file__).parent / "assets" / "dem.npz"
URL = ("https://copernicus-dem-90m.s3.amazonaws.com/Copernicus_DSM_COG_30_{ns}{lat:02d}_00_{ew}{lon:03d}_00_DEM/"
       "Copernicus_DSM_COG_30_{ns}{lat:02d}_00_{ew}{lon:03d}_00_DEM.tif")


def grid():
    """Cell-centre coordinates of the terrain grid (ascending)."""
    lon0, lat0, lon1, lat1 = config.DEM_BBOX
    r = config.DEM_RES
    lons = np.round(np.arange(lon0 + r / 2, lon1, r), 6)
    lats = np.round(np.arange(lat0 + r / 2, lat1, r), 6)
    return lons, lats


def build():
    import rasterio
    from rasterio.enums import Resampling

    lons, lats = grid()
    lon0, lat0, lon1, lat1 = config.DEM_BBOX
    per = int(round(1 / config.DEM_RES))
    dem = np.zeros((len(lats), len(lons)), dtype=np.float32)
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES"):
        for lat in range(int(lat0), int(np.ceil(lat1))):
            for lon in range(int(lon0), int(np.ceil(lon1))):
                url = URL.format(ns="N" if lat >= 0 else "S", lat=abs(lat),
                                 ew="E" if lon >= 0 else "W", lon=abs(lon))
                try:
                    with rasterio.open(url) as src:
                        tile = src.read(1, out_shape=(per, per), resampling=Resampling.average)
                except Exception as e:  # sea tiles do not exist
                    log.info("tile %s %s skipped (%s)", lat, lon, type(e).__name__)
                    continue
                tile = np.flipud(tile.astype(np.float32))  # north-up -> ascending latitude
                r0 = int(round((lat - lat0) / config.DEM_RES))
                c0 = int(round((lon - lon0) / config.DEM_RES))
                dem[r0:r0 + per, c0:c0 + per] = np.clip(tile, -50, 5000)
                log.info("tile %s %s ok", lat, lon)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT, dem=dem.astype(np.int16), lons=lons, lats=lats)
    log.info("wrote %s %s", OUT, dem.shape)


def load():
    """(dem, lons, lats) or None when the terrain file has not been built."""
    if not OUT.exists():
        return None
    f = np.load(OUT)
    return f["dem"].astype(np.float32), f["lons"], f["lats"]


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    build()

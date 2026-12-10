"""Download the EMODnet Bathymetry digital terrain model (DTM) of Europe's seas in a box.

:func:`bathymetry` asks the EMODnet web coverage service (WCS) for the box in tiles of ``tile_deg`` degrees (the
service refuses large requests and fails now and then, so each tile is retried), joins them and writes a NetCDF with
``elevation`` (m, positive up: the sea bed is negative) on ``latitude``/``longitude``. The DTM has a cell of 1/960°
(~115 m). Like the functions of :mod:`environmentaltools.download.copernicus`, it skips a file already downloaded,
never leaves a half-written file and raises a clear error.

Example::

    from environmentaltools.download import emodnet
    emodnet.bathymetry("data/bathymetry.nc", lon=(-4.0, -1.5), lat=(36.3, 37.0))
"""

import io
import time
from pathlib import Path

import numpy as np
from loguru import logger

#: EMODnet Bathymetry web coverage service.
WCS = "https://ows.emodnet-bathymetry.eu/wcs"
#: Coverage of the mean depth of the DTM.
COVERAGE = "emodnet__mean"


def _edges(low, high, step):
    edges = list(np.arange(low, high, step)) + [high]
    return [(a, b) for a, b in zip(edges[:-1], edges[1:]) if b - a > 1e-9]


def _tile(lon, lat, coverage, retries, wait):
    """One GeoTIFF tile of the WCS as a DataArray (coordinates of the cell centres)."""
    import rasterio
    import requests
    import xarray as xr

    params = [("service", "WCS"), ("version", "2.0.1"), ("request", "GetCoverage"), ("coverageId", coverage),
              ("subset", f"Lat({lat[0]},{lat[1]})"), ("subset", f"Long({lon[0]},{lon[1]})"),
              ("format", "image/tiff")]
    for attempt in range(1, retries + 1):
        r = requests.get(WCS, params=params, timeout=300)
        if r.status_code == 200 and r.headers.get("content-type", "").startswith("image/tiff"):
            break
        logger.warning(f"EMODnet answered {r.status_code} for lon {lon}, lat {lat} (attempt {attempt}/{retries})")
        if attempt == retries:
            raise RuntimeError(f"EMODnet WCS failed for lon {lon}, lat {lat}: {r.status_code} {r.text[:200]}")
        time.sleep(wait * attempt)
    with rasterio.open(io.BytesIO(r.content)) as src:
        z = src.read(1).astype("float32")
        if src.nodata is not None:
            z[z == src.nodata] = np.nan
        t = src.transform
        x = np.round(t.c + t.a * (np.arange(src.width) + 0.5), 7)
        y = np.round(t.f + t.e * (np.arange(src.height) + 0.5), 7)
    return xr.DataArray(z, coords={"latitude": y, "longitude": x}, dims=("latitude", "longitude"))


def bathymetry(output, lon, lat, tile_deg=1.0, coverage=COVERAGE, overwrite=False, retries=4, wait=10):
    """Download the EMODnet Bathymetry DTM in a box to a NetCDF.

    Args:
        output (str | Path): NetCDF file to write.
        lon, lat (tuple[float, float]): Box (minimum, maximum), in degrees.
        tile_deg (float): Size of the tiles asked to the service (the service refuses boxes much larger than 1°).
        coverage (str): Coverage of the WCS (default the mean depth, ``emodnet__mean``).
        overwrite (bool): Download again when ``output`` exists.
        retries (int): Attempts per tile (the service fails now and then with 502).
        wait (float): Seconds before the second attempt (then 2×, 3×…).

    Returns:
        Path: The file written (or the one that was there).

    Raises:
        RuntimeError: A tile failed every attempt.
    """
    import xarray as xr

    output = Path(output)
    if output.exists() and not overwrite:
        logger.info(f"{output.name} already downloaded")
        return output
    lon, lat = sorted(map(float, lon)), sorted(map(float, lat))
    tiles = [_tile(x, y, coverage, retries, wait) for y in _edges(*lat, tile_deg) for x in _edges(*lon, tile_deg)]
    logger.info(f"EMODnet bathymetry: {len(tiles)} tile(s) for lon {lon}, lat {lat}")
    z = tiles[0]
    for t in tiles[1:]:                      # each tile fills its part (the shared edges are the same cells)
        z = z.combine_first(t)
    ds = z.rename("elevation").to_dataset().sortby("latitude").sortby("longitude")
    ds["elevation"].attrs = {"units": "m", "long_name": "Elevation (positive up; sea bed negative)",
                             "source": f"EMODnet Bathymetry DTM, WCS coverage {coverage}"}
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_name(f"{output.stem}.partial{output.suffix}")
    ds.to_netcdf(tmp, encoding={"elevation": {"zlib": True, "complevel": 1}})
    tmp.replace(output)
    return output

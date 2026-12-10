"""Download from Copernicus Marine and from the Climate Data Store (CDS), all in the same way.

Four functions cover every product:

- :func:`marine`: a subset of a Copernicus Marine dataset (``copernicusmarine.subset``), gridded (models,
  reanalyses, satellite) or in situ (``platforms``). A number in ``lon``/``lat`` takes the nearest grid point, a
  pair a box.
- :func:`marine_files`: whole files of a Copernicus Marine dataset (``copernicusmarine.get``), e.g. the full record
  of a buoy in the ``history`` part of the In Situ TAC.
- :func:`cds`: any CDS dataset (``cdsapi``) from its request, optionally one file per year (``split="year"``);
  zip files are extracted.
- :func:`read_insitu`: a file of the Copernicus Marine In Situ TAC as a time series, keeping only good data
  (quality flags).

All of them skip what is already downloaded (``overwrite=False``), never leave a half-written file (they write to a
temporary name and rename it at the end), raise a clear error when a download fails and return the paths.

Credentials: Copernicus Marine with ``copernicusmarine login`` (once, in ``~/.copernicusmarine``) or the variables
``COPERNICUSMARINE_SERVICE_USERNAME`` and ``COPERNICUSMARINE_SERVICE_PASSWORD``; CDS in ``~/.cdsapirc``.

Example::

    from environmentaltools.download import copernicus as cop

    # Mediterranean wave reanalysis at the grid point nearest to the Cabo de Gata buoy
    cop.marine("cmems_mod_med_wav_my_4.2km_PT1H-i", "data/reanalysis.nc", variables=["VHM0", "VTPK", "VMDR"],
               lon=-2.475, lat=36.543, start="1998-01-01", end="2023-12-31")

    # The full record of the buoy (In Situ TAC), and its good data as a table
    files = cop.marine_files("cmems_obs-ins_med_phybgcwav_mynrt_na_irr", "data/buoy", part="history",
                             filter="*TS_MO_6100198.nc")
    buoy = cop.read_insitu(files[0], ["VHM0", "VTPK", "VMDR"])

    # Wave projections of the CDS, one file per year
    request = {"variable": ["significant_wave_height"], "experiment": "historical", "year": ["1990", "1991"]}
    cop.cds("sis-ocean-wave-timeseries", request, "data/historical_{year}.zip", split="year")
"""

import shutil
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from loguru import logger

#: Quality flags of the In Situ TAC taken as good data (1 good, 2 probably good).
GOOD_QC = (1, 2)
#: Flags of a position taken as bad (3 probably bad, 4 bad). Many moored buoys report no position (9, missing) or
#: an unchecked one (0): those instants are kept.
BAD_POSITION_QC = (3, 4)
#: Variables of an In Situ TAC file that are not measurements.
INSITU_SKIP = {"TIME", "DEPH", "PRES", "LATITUDE", "LONGITUDE", "POSITION", "PRECISE_LATITUDE", "PRECISE_LONGITUDE",
               "DC_REFERENCE", "POSITIONING_SYSTEM"}


def _range(value, name):
    """(minimum, maximum, is a point) of a coordinate given as a number or a pair."""
    if value is None:
        return None, None, False
    if np.isscalar(value):
        return float(value), float(value), True
    if len(value) != 2:
        raise ValueError(f"{name} must be a number (nearest point) or a pair (minimum, maximum), not {value!r}")
    low, high = sorted(float(v) for v in value)
    return low, high, False


def _partial(path):
    """Temporary name next to ``path`` that keeps its extension (``reanalysis.partial.nc``)."""
    return path.with_name(f"{path.stem}.partial{path.suffix}")


def marine(dataset_id, output, variables=None, lon=None, lat=None, start=None, end=None, depth=None,
           platforms=None, version=None, part=None, overwrite=False, **kwargs):
    """Download a subset of a Copernicus Marine dataset to one file.

    Args:
        dataset_id (str): Dataset identifier (e.g. ``cmems_mod_med_wav_my_4.2km_PT1H-i``), not the product one.
            ``copernicusmarine describe --contains <text>`` lists them.
        output (str | Path): File to write. The extension sets the format (``.nc``; ``.csv`` or ``.parquet`` for
            in situ data).
        variables (list[str] | None): Variables (e.g. ``["VHM0", "VTPK", "VMDR"]``); None: all of them.
        lon, lat (float | tuple[float, float] | None): A number takes the nearest grid point, a pair
            ``(minimum, maximum)`` a box; None: the whole dataset.
        start, end (str | datetime | None): Period (dates included); None: from the first or to the last date.
        depth (float | tuple[float, float] | None): As ``lon``, for datasets with depth.
        platforms (list[str] | None): Platforms of an in situ dataset (e.g. ``["6100198"]``).
        version, part (str | None): Version and part of the dataset; None: the latest and the default.
        overwrite (bool): Download again when ``output`` exists.
        **kwargs: Other arguments of ``copernicusmarine.subset`` (e.g. ``coordinates_selection_method``,
            ``netcdf_compression_level``, default 1).

    Returns:
        Path: The file written (or the one that was there).

    Raises:
        ValueError: A coordinate is neither a number nor a pair.
        Exception: Any error of the download (credentials, dataset, period), as raised by ``copernicusmarine``.
    """
    import copernicusmarine

    output = Path(output)
    if output.exists() and not overwrite:
        logger.info(f"{output.name} already downloaded")
        return output
    output.parent.mkdir(parents=True, exist_ok=True)
    lon_min, lon_max, lon_point = _range(lon, "lon")
    lat_min, lat_max, lat_point = _range(lat, "lat")
    depth_min, depth_max, depth_point = _range(depth, "depth")
    kwargs.setdefault("coordinates_selection_method", "nearest" if (lon_point or lat_point or depth_point)
                      else "inside")
    if output.suffix.lower() == ".nc":
        kwargs.setdefault("netcdf_compression_level", 1)
    elif output.suffix.lower() in (".csv", ".parquet"):
        kwargs.setdefault("file_format", output.suffix.lower()[1:])
    tmp = _partial(output)
    tmp.unlink(missing_ok=True)
    logger.info(f"Downloading {dataset_id} to {output.name}")
    copernicusmarine.subset(
        dataset_id=dataset_id, dataset_version=version, dataset_part=part, variables=variables,
        minimum_longitude=lon_min, maximum_longitude=lon_max, minimum_latitude=lat_min, maximum_latitude=lat_max,
        minimum_depth=depth_min, maximum_depth=depth_max, start_datetime=start, end_datetime=end,
        platform_ids=platforms, output_directory=output.parent, output_filename=tmp.name, overwrite=True,
        disable_progress_bar=True, **kwargs)
    if not tmp.exists():
        raise RuntimeError(f"copernicusmarine did not write {tmp.name} ({dataset_id})")
    tmp.replace(output)
    return output


def marine_files(dataset_id, output_dir, filter=None, regex=None, part=None, version=None, overwrite=False,
                 **kwargs):
    """Download whole files of a Copernicus Marine dataset (e.g. the record of a buoy) to a folder.

    Args:
        dataset_id (str): Dataset identifier (e.g. ``cmems_obs-ins_med_phybgcwav_mynrt_na_irr``).
        output_dir (str | Path): Folder where the files are written, without the folders of the server.
        filter (str | None): Pattern of the files (e.g. ``"*TS_MO_6100198.nc"``).
        regex (str | None): Regular expression of the files, instead of ``filter``.
        part, version (str | None): Part (e.g. ``"history"``, the full record of each platform of an in situ
            dataset) and version of the dataset; None: the default and the latest.
        overwrite (bool): Download again the files that exist.
        **kwargs: Other arguments of ``copernicusmarine.get``.

    Returns:
        list[Path]: The files (downloaded or already there).

    Raises:
        FileNotFoundError: No file of the dataset matches ``filter``/``regex``.
    """
    import copernicusmarine

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    query = dict(dataset_id=dataset_id, dataset_version=version, dataset_part=part, filter=filter, regex=regex,
                 output_directory=output_dir, no_directories=True, disable_progress_bar=True, **kwargs)
    # copernicusmarine does not take skip_existing with no_directories: list the files first (dry run)
    listed = copernicusmarine.get(dry_run=True, overwrite=True, **query)   # overwrite: the real names, not "_(1)"
    files = [output_dir / Path(f.filename).name for f in (listed.files if listed else [])]
    if not files:
        raise FileNotFoundError(f"no file of {dataset_id} (part {part}) matches {filter or regex!r}")
    if overwrite or not all(f.exists() for f in files):
        logger.info(f"Downloading {len(files)} file(s) of {dataset_id} to {output_dir}")
        copernicusmarine.get(overwrite=True, **query)
    else:
        logger.info(f"{len(files)} file(s) of {dataset_id} already downloaded")
    return files


def _extract(archive, folder):
    """Extract a zip file to ``folder`` (through a temporary folder) and return the files."""
    tmp = folder.with_name(f"{folder.name}.partial")
    shutil.rmtree(tmp, ignore_errors=True)
    with zipfile.ZipFile(archive) as z:
        z.extractall(tmp)
    shutil.rmtree(folder, ignore_errors=True)
    tmp.replace(folder)
    return sorted(p for p in folder.rglob("*") if p.is_file())


def _cds_one(client, dataset, request, output, overwrite, unzip):
    folder = output.with_suffix("")
    if not overwrite:
        if unzip and folder.is_dir() and any(folder.iterdir()):
            logger.info(f"{folder.name} already downloaded")
            return sorted(p for p in folder.rglob("*") if p.is_file())
        if output.exists():
            logger.info(f"{output.name} already downloaded")
            return [output]
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = _partial(output)
    tmp.unlink(missing_ok=True)
    logger.info(f"Requesting {dataset} to the CDS for {output.name}")
    client.retrieve(dataset, request, str(tmp))
    if not tmp.exists() or tmp.stat().st_size == 0:
        raise RuntimeError(f"the CDS returned no data for {output.name} ({dataset})")
    if unzip and zipfile.is_zipfile(tmp):
        files = _extract(tmp, folder)
        tmp.unlink()
        return files
    tmp.replace(output)
    return [output]


def cds(dataset, request, output, split=None, overwrite=False, unzip=True):
    """Download any dataset of the Climate Data Store (CDS) from its request.

    The request is the one of the dataset's "Download" tab ("Show API request"). With ``split`` a request is sent
    for each value of that key (e.g. one year at a time), which the CDS serves faster and which can be resumed.

    Args:
        dataset (str): Dataset name (e.g. ``sis-ocean-wave-timeseries``, ``reanalysis-era5-single-levels``).
        request (dict): Request of the dataset.
        output (str | Path): File to write. With ``split``, a pattern with the key in braces
            (``"data/historical_{year}.zip"``).
        split (str | None): Key of ``request`` whose values go one by one (e.g. ``"year"``).
        overwrite (bool): Download again what exists.
        unzip (bool): Extract a zip file to a folder with the name of ``output`` without extension (the zip is
            removed).

    Returns:
        list[Path]: The files (downloaded or already there; those extracted from a zip).

    Raises:
        ValueError: ``split`` is not a key of ``request``, or ``output`` has no ``{split}``.
        Exception: Any error of the CDS (credentials, request, licence not accepted), as raised by ``cdsapi``.
    """
    import cdsapi

    client = cdsapi.Client()
    if split is None:
        return _cds_one(client, dataset, request, Path(output), overwrite, unzip)
    if split not in request:
        raise ValueError(f"split={split!r} is not a key of the request")
    if f"{{{split}}}" not in str(output):
        raise ValueError(f"output must contain {{{split}}} to write one file per {split}: {output}")
    values = request[split] if isinstance(request[split], (list, tuple)) else [request[split]]
    files = []
    for value in values:
        files += _cds_one(client, dataset, {**request, split: [value]}, Path(str(output).format(**{split: value})),
                          overwrite, unzip)
    return files


def read_insitu(file_name, variables=None, good_qc=GOOD_QC, check_position=True):
    """Read a file of the Copernicus Marine In Situ TAC (one platform) as a time series of good data.

    A value is kept when its quality flag (``<variable>_QC``) and the one of its time (``TIME_QC``) are in
    ``good_qc``; the rest are NaN. With ``check_position``, the instants whose position is flagged bad
    (``POSITION_QC`` in :data:`BAD_POSITION_QC`) are left out too: a measurement can be flagged good while a moored
    buoy is off its mooring (e.g. towed to port). A missing or unchecked position (flags 9 and 0, common in moored
    buoys that do not report it) does not leave the instant out. When a variable has several depths, the one with
    most good data is taken.

    Args:
        file_name (str | Path): NetCDF file of the TAC (e.g. ``IR_TS_MO_6100198.nc``).
        variables (list[str] | None): Variables (e.g. ``["VHM0", "VTPK", "VMDR"]``); None: every measured one.
        good_qc (tuple[int]): Flags taken as good (OceanSITES: 1 good, 2 probably good, 3 probably bad, 4 bad,
            8 interpolated, 9 missing).
        check_position (bool): Leave out also the instants whose position is flagged bad (``POSITION_QC`` 3 or 4).

    Returns:
        pd.DataFrame: Indexed by time (``time``, UTC without zone), one column per variable, rows without any good
        value left out. ``attrs`` has ``platform``, ``lon``, ``lat`` (nominal position of the file), ``units`` and
        ``long_name`` (per variable).

    Raises:
        KeyError: A variable is not in the file.
    """
    import xarray as xr

    with xr.open_dataset(file_name, mask_and_scale=True, decode_times=True) as ds:
        if variables is None:
            variables = [v for v in ds.data_vars if not v.endswith("_QC") and v not in INSITU_SKIP
                         and "TIME" in ds[v].dims]
        missing = [v for v in variables if v not in ds]
        if missing:
            raise KeyError(f"{Path(file_name).name} has no {missing}; it has {sorted(ds.data_vars)}")
        good_time = np.isin(ds["TIME_QC"].values, good_qc) if "TIME_QC" in ds else np.ones(ds.sizes["TIME"], bool)
        if check_position and "POSITION_QC" in ds and ds["POSITION_QC"].dims == ("TIME",):
            good_time &= ~np.isin(ds["POSITION_QC"].values, BAD_POSITION_QC)
        data, units, names = {}, {}, {}
        for v in variables:
            values = ds[v].values.astype(float)
            if f"{v}_QC" in ds:
                values = np.where(np.isin(ds[f"{v}_QC"].values, good_qc), values, np.nan)
            if values.ndim == 2:
                values = values[:, np.argmax(np.sum(~np.isnan(values), axis=0))]
            data[v] = np.where(good_time, values, np.nan)
            units[v], names[v] = ds[v].attrs.get("units", ""), ds[v].attrs.get("long_name", v)
        out = pd.DataFrame(data, index=pd.DatetimeIndex(ds["TIME"].values, name="time")).dropna(how="all")
        out.attrs = {"platform": ds.attrs.get("platform_code", Path(file_name).stem),
                     "lon": float(np.nanmean(ds["LONGITUDE"].values)) if "LONGITUDE" in ds else np.nan,
                     "lat": float(np.nanmean(ds["LATITUDE"].values)) if "LATITUDE" in ds else np.nan,
                     "units": units, "long_name": names}
    return out.sort_index()

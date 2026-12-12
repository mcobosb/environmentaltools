"""Readers of BARRIER results: NetCDF output, series at points, tidal mean and comparison of runs."""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

#: Default variables of :func:`compare`: ``{variable: tolerance}`` (largest difference taken as "equal").
COMPARE_TOLERANCES = {"eta": 0.005, "Q": 1.0, "S": 0.05, "A": 1.0}


def latest_output(folder):
    """Newest NetCDF output in ``folder``.

    Raises:
        FileNotFoundError: If there is none.
    """
    ncs = sorted(Path(folder).glob("*.nc"), key=os.path.getmtime)
    if not ncs:
        raise FileNotFoundError(f"No BARRIER output (*.nc) in {folder}")
    return ncs[-1]


def distance_to_mouth(x):
    """Distance (km) from each section to the mouth (downstream boundary, the section with the largest ``x``)."""
    x = np.asarray(x, dtype=float)
    return (x.max() - x) / 1000.0


def read_output(nc):
    """Open a BARRIER NetCDF output.

    Adds the coordinates ``date`` (on ``time``, from the global attribute
    ``time_offset``) and ``km`` (on ``x``, distance to the mouth in km) and, when the output has the
    bank coordinates, the variable ``W`` (see :func:`bank_width`).

    Args:
        nc (str | Path): NetCDF file, or a folder (its newest output is read).

    Returns:
        xr.Dataset: Variables with dimensions ``(time, x)`` (``eta``, ``Q``, ``S``, ``A``…).
    """
    nc = Path(nc)
    if nc.is_dir():
        nc = latest_output(nc)
    ds = xr.open_dataset(nc)
    start = pd.Timestamp(ds.attrs["time_offset"])
    ds = ds.assign_coords(date=("time", start + pd.to_timedelta(ds["time"].values, unit="s")),
                          km=("x", distance_to_mouth(ds["x"].values)))
    ds.attrs["source_file"] = str(nc)
    if BANK_VARIABLES <= set(ds.data_vars):
        ds["W"] = bank_width(ds)
    return ds


BANK_VARIABLES = {"xl_utm_x", "xl_utm_y", "xr_utm_x", "xr_utm_y"}


def bank_width(ds):
    """Width of the water surface between the banks, from the bank coordinates of the output.

    It is the straight distance between the left and right bank points (``xl_utm_*``, ``xr_utm_*``), which
    BARRIER interpolates in the columns ``xl`` and ``xr`` of the cross-section table with the wetted area:
    it is the width that goes with ``A`` (``dA/dh``). It is not the column ``B``, which BARRIER uses as width
    in the celerity ``c = sqrt(g A / B)`` and which can differ from ``xr - xl`` if the table was not built
    consistently. Equal to ``xr - xl`` when both banks lie on one straight line.

    Args:
        ds (xr.Dataset): Output with ``xl_utm_x``, ``xl_utm_y``, ``xr_utm_x`` and ``xr_utm_y``.

    Returns:
        xr.DataArray: Width (m), dimensions ``(time, x)``.
    """
    w = np.hypot(ds["xr_utm_x"] - ds["xl_utm_x"], ds["xr_utm_y"] - ds["xl_utm_y"])
    return w.assign_attrs(long_name="Water surface width between banks (xr - xl, the width that goes with A; not the column B of the geometry)", units="m",
                          description="Distance between the left and right bank points (xr - xl), the width that "
                                      "goes with A; not the column B of the cross-sections")


def time_step_hours(ds):
    """Output time step of ``ds`` in hours."""
    return float(np.median(np.diff(ds["time"].values))) / 3600.0


def tidal_mean(values, window_hours=25, step_hours=1.0):
    """Centred moving mean over ``window_hours`` along the first axis (removes the tidal oscillation).

    The 25-h window removes the semidiurnal and diurnal tides and leaves the subtidal
    signal. Values are NaN at the ends, where the window does not fit.

    Args:
        values (array_like | pd.DataFrame): Series with time along the first axis.
        window_hours (float): Window length in hours.
        step_hours (float): Time step of ``values`` in hours.

    Returns:
        np.ndarray: Filtered values, same shape as ``values``.
    """
    window = max(1, int(round(window_hours / step_hours)))
    arr = np.asarray(values, dtype=float)
    out = pd.DataFrame(arr.reshape(len(arr), -1)).rolling(window, center=True).mean().to_numpy()
    return out.reshape(arr.shape)


def nearest_sections(ds, km):
    """Index of the section closest to each distance to the mouth ``km``."""
    km_model = ds["km"].values if "km" in ds.coords else distance_to_mouth(ds["x"].values)
    return [int(np.argmin(np.abs(km_model - k))) for k in np.atleast_1d(km)]


def extract_points(ds, points, variables=("eta", "S")):
    """Time series of BARRIER variables at points along the channel.

    Each point is a section of the model: the one given (``section``, 0 = upstream boundary) or the closest to its
    distance to the mouth (``km``).

    Args:
        ds (xr.Dataset): Output read with :func:`read_output`.
        points (pd.DataFrame | dict): Columns ``name`` and ``km`` (distance to the mouth) and/or ``section``, or
            ``{name: km}``.
        variables (list[str]): Variables with dimensions ``(time, x)``.

    Returns:
        tuple[pd.DataFrame, dict]: Points (``name``, ``km`` and ``section`` asked for, ``section`` used,
        ``km_section`` and, if the output has the bank coordinates, ``utm_x``/``utm_y`` of the section centre
        averaged in time) sorted from the mouth upstream, and ``{variable: DataFrame}`` indexed by ``date`` with
        one column ``"<name> (km <km_section>)"`` per point.
    """
    if isinstance(points, dict):
        points = pd.DataFrame({"name": list(points), "km": list(points.values())})
    points = points.copy()
    for col in ("km", "section"):
        if col not in points:
            points[col] = np.nan
    points = points.dropna(subset=["name"]).reset_index(drop=True)
    if (points["km"].isna() & points["section"].isna()).any():
        raise ValueError("extract_points: every point needs 'km' or 'section'")
    by_km = points["section"].isna()
    section = points["section"].to_numpy(dtype=float, copy=True)   # pandas 3: read-only otherwise
    section[by_km.to_numpy()] = nearest_sections(ds, points.loc[by_km, "km"].to_numpy(dtype=float))
    if ((section < 0) | (section >= ds.sizes["x"])).any():
        raise ValueError(f"extract_points: sections go from 0 to {ds.sizes['x'] - 1}")
    points["section"] = section.astype(int)
    idx = list(points["section"])
    points["km_section"] = ds["km"].values[idx].round(2)
    for axis in ("x", "y"):
        if f"xl_utm_{axis}" in ds and f"xr_utm_{axis}" in ds:
            centre = (ds[f"xl_utm_{axis}"] + ds[f"xr_utm_{axis}"]) / 2   # banks move with the level
            points[f"utm_{axis}"] = centre.isel(x=idx).mean("time").values.astype(float).round(1)   # float32: e+06
    points = points.sort_values("km_section", kind="stable").reset_index(drop=True)
    idx = list(points["section"])
    columns = [f"{n} (km {k:g})" for n, k in zip(points["name"], points["km_section"])]
    dates = pd.DatetimeIndex(ds["date"].values, name="date")
    series = {var: pd.DataFrame(ds[var].isel(x=idx).values, index=dates, columns=columns) for var in variables}
    return points, series


def _common_steps(ref, new):
    """Positions of the common time steps of two outputs: by date when both have it, else the first ones."""
    if "date" in ref.coords and "date" in new.coords:
        common = np.intersect1d(ref["date"].values, new["date"].values)
        return (np.flatnonzero(np.isin(ref["date"].values, common)),
                np.flatnonzero(np.isin(new["date"].values, common)))
    n = min(ref.sizes["time"], new.sizes["time"])
    return np.arange(n), np.arange(n)


def _on_sections_of(values, km_from, km_to):
    """``values`` (time, x) on the sections ``km_from``, linearly interpolated in km to ``km_to`` (NaN outside)."""
    order = np.argsort(km_from)
    k, v = km_from[order], values[:, order]
    out = np.full((values.shape[0], len(km_to)), np.nan)
    for row in range(values.shape[0]):
        ok = np.isfinite(v[row])
        if ok.sum() > 1:
            out[row] = np.interp(km_to, k[ok], v[row, ok], left=np.nan, right=np.nan)
    return out


def compare(ref, new, tolerances=None):
    """Compare two BARRIER outputs over their common time steps (e.g. a new run against a reference).

    The time steps are matched by date. When the outputs have different sections (another geometry), the
    reference is interpolated in km (distance to the mouth) to the sections of ``new``.

    Args:
        ref (xr.Dataset): Reference output.
        new (xr.Dataset): Output compared with it.
        tolerances (dict | None): ``{variable: tolerance}`` (default :data:`COMPARE_TOLERANCES`); variables
            missing in either output are skipped.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: Summary per variable (``rmse``, ``max_abs_diff``,
        ``tolerance``, ``within_tolerance``, ``nan_steps_new``, ``steps``, ``sections``: ``same`` or
        ``interpolated in km``) and RMSE per section of ``new`` (``section``, ``km``, ``rmse_<variable>``).
    """
    # only the variables of both outputs: a run without salinity (e.g. a calibration of levels) has no S
    tolerances = {v: t for v, t in (tolerances or COMPARE_TOLERANCES).items() if v in ref and v in new}
    if not tolerances:
        raise ValueError("No variable to compare: none of the tolerances is in both outputs")
    i_ref, i_new = _common_steps(ref, new)
    if not len(i_ref):
        raise ValueError("The two outputs have no time step in common")
    km_ref = ref["km"].values if "km" in ref.coords else distance_to_mouth(ref["x"].values)
    km_new = new["km"].values if "km" in new.coords else distance_to_mouth(new["x"].values)
    same = ref.sizes["x"] == new.sizes["x"] and np.allclose(km_ref, km_new)
    rows, per_section = [], {}
    for var, tol in tolerances.items():
        a = ref[var].isel(time=i_ref).values
        b = new[var].isel(time=i_new).values
        if not same:
            a = _on_sections_of(a, km_ref, km_new)
        diff = b - a
        max_abs = float(np.nanmax(np.abs(diff)))
        rows.append({"variable": var, "units": ref[var].attrs.get("units", ""),
                     "rmse": float(np.sqrt(np.nanmean(diff ** 2))), "max_abs_diff": max_abs,
                     "tolerance": tol, "within_tolerance": max_abs <= tol,
                     "nan_steps_new": int(np.isnan(b).any(axis=1).sum()), "steps": len(i_ref),
                     "sections": "same" if same else "interpolated in km"})
        per_section[f"rmse_{var}"] = np.sqrt(np.nanmean(diff ** 2, axis=0))
    sections = pd.DataFrame({"section": np.arange(new.sizes["x"]), "km": km_new.round(2), **per_section})
    return pd.DataFrame(rows), sections


def read_project(project, variables=None):
    """Outputs of every finished case of a project.

    Args:
        project (BarrierProject): Project configuration.
        variables (list[str] | None): Keep only these variables.

    Returns:
        dict: ``{case: xr.Dataset}``.
    """
    out = {}
    for case in project.case_names:
        res = project.results_dir / case
        if (res / "done.json").exists():
            ds = read_output(res)
            out[case] = ds[variables] if variables else ds
    return out

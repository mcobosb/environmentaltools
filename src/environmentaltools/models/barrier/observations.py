"""The cases of a BARRIER project against observations (mode ``observations`` of the analysis, block 4).

Set in the section ``observations`` of the project file (see ``barrier_template.yaml``)::

    observations:
      file: observations.csv      # time and one column per station (m, psu…); empty = no data
      stations: stations.csv      # one row per station: name, variable (eta, S…), datum, km, x, y, note
      start: 2008-08-01           # comparison period (without the spin-up)
      end: 2008-09-27
      window_hours: 25            # tidal mean for the variables other than the level
      figure_days: null           # days per figure; null: a figure per calendar month
      cases: null                 # null: every case with a result and every output of 'external'

Each station takes the section of each output closest to its position ``x, y`` (the centre between the banks,
averaged in time; same coordinates as the DEM) or, if there is none, to its ``km`` (distance to the mouth). The
model is interpolated to the instants of the observations in the period. Metrics:

- level (``eta``): mean, bias and RMSE (only with a datum); RMSE of the oscillation (each series without its mean),
  standard deviation, high and low water per tidal cycle, tidal range and peak lag. A station with ``datum: none``
  (e.g. a pressure gauge without a known zero) gets only what does not depend on the absolute level;
- any other variable (``S``…): mean, bias, RMSE and correlation, of the instantaneous values and of the tidal mean
  (``window_hours`` moving mean, which does not depend on a shift of the clock of the observations).

Written in ``postprocess_dir/observations/``: ``observations.xlsx`` (sheet ``summary`` with the cases side by side,
one sheet per variable with every metric, ``outputs``) and, per output and variable, one figure per calendar month
of the period, or per ``figure_days`` days (``<output>_<variable>_<2008-08>.png``): one panel per station, observed
and model as they are, to see them tide by tide. Done again when the observations, the stations, the section ``observations`` or
``external``, or the result of a case change.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .postprocess import _source, available_outputs
from .read import read_output

FOLDER = "observations"
TABLE = "observations.xlsx"            # written last: marks the comparison as done
SETTINGS = "observations_settings.json"
#: Defaults of the section ``observations`` of the project file.
OBSERVATION_DEFAULTS = {"file": None, "stations": None, "start": None, "end": None, "window_hours": 25,
                        "min_coverage": 0.8, "cases": None, "peak_separation_hours": 6.0, "peak_match_hours": 6.5,
                        "high_low_prominence": 0.1, "figure_days": None}
OBSERVATION_KEYS = set(OBSERVATION_DEFAULTS)
NO_DATUM = {"none", "no", "false", ""}
#: Metrics of the sheet ``summary``, per variable (the level: ``rmse`` only with a datum)
SUMMARY = {"eta": ["bias", "rmse", "rmse_oscillation", "range_diff", "peak_lag_h"],
           None: ["bias_tidal_mean", "rmse_tidal_mean", "corr_tidal_mean"]}


def read_observations(file_name, stations_file):
    """Observations and stations of a comparison.

    Args:
        file_name (str | Path): CSV (or xlsx) with the time (UTC, first column) and one column per station.
        stations_file (str | Path): CSV (or xlsx), one row per station: ``name`` and ``variable`` (a variable of
            the BARRIER output: ``eta``, ``S``…) and, optional, ``datum`` (``none``: the level has no known zero),
            ``km`` (distance to the mouth), ``x``, ``y`` (position, coordinates of the model) and ``note``.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: Stations, and observations indexed by time (one column per station).
    """
    def read(f):
        f = Path(f)
        return pd.read_excel(f) if f.suffix.lower() in (".xlsx", ".xls") else pd.read_csv(f)

    stations = read(stations_file)
    missing = {"name", "variable"} - set(stations.columns)
    if missing:
        raise ValueError(f"observations: the stations need the columns {sorted(missing)} ({stations_file})")
    if "km" not in stations and not {"x", "y"} <= set(stations.columns):
        raise ValueError(f"observations: the stations need 'km' or 'x' and 'y' ({stations_file})")
    stations["name"] = stations["name"].astype(str)
    obs = read(file_name)
    obs = obs.set_index(pd.DatetimeIndex(pd.to_datetime(obs.iloc[:, 0]), name="time")).iloc[:, 1:]
    obs.columns = obs.columns.astype(str)
    absent = sorted(set(stations["name"]) - set(obs.columns))
    if absent:
        raise ValueError(f"observations: no column in {Path(file_name).name} for the stations {absent}")
    return stations.reset_index(drop=True), obs.astype(float)


def has_datum(station):
    """False if the station says ``datum: none`` (its level has no known zero)."""
    d = station.get("datum")
    return not (d is None or (isinstance(d, float) and np.isnan(d)) or str(d).strip().lower() in NO_DATUM)


def station_sections(ds, stations):
    """Section of ``ds`` used for each station: the closest to its ``x, y`` or, without them, to its ``km``.

    Returns:
        pd.DataFrame: ``name``, ``section``, ``km_section`` (km to the mouth), ``distance_m`` (from the station to
        the centre of the section; empty when located by km) and ``located_by`` (``x, y`` or ``km``).
    """
    rows = []
    banks = all(f"x{s}_utm_{a}" in ds for s in "lr" for a in "xy")
    if banks:
        cx = ((ds["xl_utm_x"] + ds["xr_utm_x"]) / 2).mean("time", skipna=True).values
        cy = ((ds["xl_utm_y"] + ds["xr_utm_y"]) / 2).mean("time", skipna=True).values
    km = ds["km"].values
    for _, st in stations.iterrows():
        xy = banks and pd.notna(st.get("x")) and pd.notna(st.get("y"))
        if xy:
            d = np.hypot(cx - float(st["x"]), cy - float(st["y"]))
            i, dist, how = int(np.nanargmin(d)), float(np.nanmin(d)), "x, y"
        elif pd.notna(st.get("km")):
            i, dist, how = int(np.argmin(np.abs(km - float(st["km"])))), np.nan, "km"
        else:
            raise ValueError(f"observations: station {st['name']} has no x, y (or the output no bank coordinates) "
                             "and no km")
        rows.append({"name": st["name"], "section": i, "km_section": round(float(km[i]), 2),
                     "distance_m": round(dist) if np.isfinite(dist) else np.nan, "located_by": how})
    return pd.DataFrame(rows)


def _peak_lag_hours(times, obs, mod, separation_hours, match_hours):
    """Mean lag (h) from each observed peak to the closest model peak (model later: positive)."""
    from scipy.signal import find_peaks

    if len(times) < 3:
        return np.nan, 0
    distance = max(1, int(pd.Timedelta(hours=separation_hours) / times.to_series().diff().median()))
    prominence = max(0.02, 0.05 * float(np.nanmax(obs) - np.nanmin(obs)))
    op, _ = find_peaks(obs, distance=distance, prominence=prominence)
    mp, _ = find_peaks(mod, distance=distance, prominence=prominence)
    if len(op) == 0 or len(mp) == 0:
        return np.nan, 0
    o_ns, m_ns = times.take(op).asi8, times.take(mp).asi8
    lags = [(m_ns[int(np.argmin(np.abs(m_ns - t)))] - t) / 3.6e12 for t in o_ns]
    lags = [v for v in lags if abs(v) <= match_hours]
    return (float(np.mean(lags)), len(lags)) if lags else (np.nan, 0)


def _high_low(times, obs, mod, separation_hours, prominence):
    """Mean high water, low water and tidal range per cycle, observed and modelled, on the same cycles: the cycles
    are those of the observed high waters (high water: maximum within ± half the separation; low water: minimum
    between two observed high waters, so a double low water counts once; range: each high water minus the next low
    water)."""
    from scipy.signal import find_peaks

    nan = (np.nan,) * 6
    if len(times) < 3:
        return nan
    distance = max(1, int(pd.Timedelta(hours=separation_hours) / times.to_series().diff().median()))
    hi, _ = find_peaks(obs, distance=distance, prominence=prominence)
    if len(hi) < 2:
        return nan
    half = distance // 2
    hw = np.array([(obs[max(0, i - half):i + half + 1].max(), mod[max(0, i - half):i + half + 1].max()) for i in hi])
    lw = np.array([(obs[i:j + 1].min(), mod[i:j + 1].min()) for i, j in zip(hi[:-1], hi[1:])])
    rng = hw[:len(lw)] - lw
    return hw[:, 0].mean(), hw[:, 1].mean(), lw[:, 0].mean(), lw[:, 1].mean(), rng[:, 0].mean(), rng[:, 1].mean()


def _tidal_mean(series, step, window_hours, min_coverage=None):
    """Centred moving mean of ``window_hours`` on a grid of ``step`` (bins centred on the grid instants); with
    ``min_coverage``, only where the window has that fraction of values."""
    grid = series.resample(step, offset=-step / 2).mean()
    grid.index = grid.index + step / 2
    win = max(1, int(round(pd.Timedelta(hours=window_hours) / step)))
    need = win if min_coverage is None else int(np.ceil(min_coverage * win))
    return grid.rolling(win, center=True, min_periods=need).mean()     # NaN where the window lacks data (gaps)


def level_metrics(times, obs, mod, datum, settings):
    """Metrics of the level at one station (see the module docstring)."""
    err = mod - obs
    z = 1.0 if datum else np.nan       # without a datum: nothing that depends on the absolute level
    lag, n_peaks = _peak_lag_hours(times, obs, mod, settings["peak_separation_hours"], settings["peak_match_hours"])
    hw_o, hw_m, lw_o, lw_m, rg_o, rg_m = _high_low(times, obs, mod, settings["peak_separation_hours"],
                                                   settings["high_low_prominence"])
    return {"obs_mean": obs.mean() * z, "model_mean": mod.mean(), "bias": err.mean() * z,
            "rmse": float(np.sqrt(np.mean(err ** 2))) * z,
            "rmse_oscillation": float(np.sqrt(np.mean(((mod - mod.mean()) - (obs - obs.mean())) ** 2))),
            "obs_std": obs.std(), "model_std": mod.std(), "high_water_obs": hw_o * z, "high_water_diff": (hw_m - hw_o) * z,
            "low_water_obs": lw_o * z, "low_water_diff": (lw_m - lw_o) * z, "range_obs": rg_o, "range_diff": rg_m - rg_o,
            "peak_lag_h": lag, "n_peaks": n_peaks}


def scalar_metrics(obs, mod, o_tm, m_tm):
    """Metrics of any other variable at one station: instantaneous and of the tidal mean."""
    err = mod - obs
    j = pd.concat([o_tm.rename("o"), m_tm.rename("m")], axis=1, join="inner").dropna()
    e = j["m"] - j["o"]
    return {"obs_mean": obs.mean(), "model_mean": mod.mean(), "bias": err.mean(),
            "rmse": float(np.sqrt(np.mean(err ** 2))),
            "corr": float(np.corrcoef(obs, mod)[0, 1]) if len(obs) > 2 else np.nan,
            "n_tidal_mean": len(j), "bias_tidal_mean": e.mean() if len(j) else np.nan,
            "rmse_tidal_mean": float(np.sqrt(np.mean(e ** 2))) if len(j) else np.nan,
            "corr_tidal_mean": j["m"].corr(j["o"]) if len(j) > 2 else np.nan}


def compare_with_observations(ds, name, stations, obs, settings):
    """One BARRIER output against the observations of the stations.

    Args:
        ds (xr.Dataset): Output read with :func:`~environmentaltools.models.barrier.read_output`.
        name (str): Name of the output (case or external).
        stations (pd.DataFrame): Stations (see :func:`read_observations`).
        obs (pd.DataFrame): Observations indexed by time, one column per station.
        settings (dict): Section ``observations`` of the project (with the defaults).

    Returns:
        tuple[dict, dict]: ``{variable: DataFrame}`` with one row per station and its metrics, and
        ``{variable: {station: (observed, model, observed tidal mean, model tidal mean)}}`` for the figures.
    """
    s = {**OBSERVATION_DEFAULTS, **settings}
    start = pd.Timestamp(s["start"]) if s["start"] else obs.index[0]
    end = pd.Timestamp(s["end"]) if s["end"] else obs.index[-1]
    dates = pd.DatetimeIndex(ds["date"].values)
    step = dates.to_series().diff().median()
    sections = station_sections(ds, stations).set_index("name")
    rows, series = {}, {}
    for _, st in stations.iterrows():
        var = st["variable"]
        if var not in ds:
            raise ValueError(f"observations: {name} has no variable '{var}' (station {st['name']})")
        sec = sections.loc[st["name"]]
        mod_all = pd.Series(ds[var].isel(x=int(sec["section"])).values.astype(float), index=dates)
        o = obs[st["name"]].loc[start:end].dropna()
        m = np.interp(o.index.asi8, dates.asi8, mod_all.to_numpy(), left=np.nan, right=np.nan)
        ok = np.isfinite(m)
        t, ov, mv = o.index[ok], o.to_numpy()[ok], m[ok]
        row = {"output": name, "station": st["name"], **sec.to_dict(), "n": int(ok.sum()),
               "first": t[0] if len(t) else pd.NaT, "last": t[-1] if len(t) else pd.NaT}
        mod = mod_all.loc[start:end]
        o_tm = m_tm = pd.Series(dtype=float)
        if var == "eta":
            datum = has_datum(st)
            row["datum"] = "yes" if datum else "none"
            if len(t):
                row.update(level_metrics(t, ov, mv, datum, s))
            if not datum and len(t):       # the figure shows each series without its mean
                o, mod = o - ov.mean(), mod - mv.mean()
        else:
            if s["window_hours"]:
                o_tm = _tidal_mean(o, step, s["window_hours"], s["min_coverage"]) if len(o) else o_tm
                m_tm = _tidal_mean(mod_all, step, s["window_hours"]).loc[start:end]
            if len(t):
                row.update(scalar_metrics(ov, mv, o_tm, m_tm))
        row["note"] = st.get("note", "") if pd.notna(st.get("note", "")) else ""
        rows.setdefault(var, []).append(row)
        series.setdefault(var, {})[st["name"]] = (o, mod, o_tm, m_tm)
    return {v: pd.DataFrame(r) for v, r in rows.items()}, series


def figure_windows(start, end, days=None):
    """Time windows of the figures: calendar months (``days`` None) or ``days`` days from ``start``.

    Returns:
        list[tuple[pd.Timestamp, pd.Timestamp, str]]: start, end and tag of each window (``2008-08`` for a month,
        ``2008-08-01`` otherwise), clipped to ``[start, end]``.
    """
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    if days:
        edges = list(pd.date_range(start, end, freq=f"{float(days)}D"))
        fmt = "%Y-%m-%d"
    else:
        edges = [start] + [t for t in pd.date_range(start.to_period("M").to_timestamp(), end, freq="MS") if t > start]
        fmt = "%Y-%m"
    edges = edges + [end] if edges[-1] < end else edges
    return [(a, b, f"{a:{fmt}}") for a, b in zip(edges[:-1], edges[1:])]


def _break_gaps(series, factor=2.0):
    """The series with a NaN inside every gap longer than ``factor`` times its usual step, so a line is not drawn
    across it."""
    if len(series) < 3:
        return series
    dt = series.index.to_series().diff()
    gaps = dt > factor * dt.median()
    if not gaps.any():
        return series
    holes = pd.Series(np.nan, index=series.index[gaps] - dt[gaps] / 2)
    return pd.concat([series, holes]).sort_index()


def plot_observations(name, variable, series, table, units="", start=None, end=None, title=None, file_name=None):
    """One panel per station (from the mouth on top), observed and model as they are (no tidal mean) between
    ``start`` and ``end``, with the bias and RMSE of the window in the title of each panel. Observations denser
    than the model output are drawn as a thin line under the model; sparser ones, as points over it."""
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    from .plot import INK, MUTED, REF_COLOR, _save, _style

    table = table.set_index("station")
    names = list(table.sort_values("km_section").index)
    start = pd.Timestamp(start) if start is not None else min(series[n][0].index.min() for n in names)
    end = pd.Timestamp(end) if end is not None else max(series[n][0].index.max() for n in names)
    days = max(1.0, (end - start) / pd.Timedelta(days=1))
    fig, axes = plt.subplots(len(names), 1, figsize=(max(10.0, min(22.0, 0.7 * days + 2)), 1.75 * len(names) + 1.0),
                             sharex=True, squeeze=False)
    for ax, st in zip(axes[:, 0], names):
        o, mod = series[st][0].loc[start:end], series[st][1].loc[start:end]
        r = table.loc[st]
        step_o = o.index.to_series().diff().median() if len(o) > 1 else pd.Timedelta(0)
        step_m = mod.index.to_series().diff().median() if len(mod) > 1 else pd.Timedelta(0)
        line = _break_gaps(o)
        if len(o) > 1 and step_o < step_m:          # e.g. a gauge every 5 min against an hourly output
            ax.plot(line.index, line, color=INK, lw=0.9, label="observed", zorder=2)
            ax.plot(mod.index, mod, color=REF_COLOR, lw=1.1, label="model", zorder=3)
        else:
            ax.plot(mod.index, mod, color=REF_COLOR, lw=1.1, label="model", zorder=2)
            ax.plot(line.index, line, "-", color=INK, lw=0.6, zorder=3)
            ax.plot(o.index, o, "o", color=INK, ms=1.3, label="observed", zorder=3)
        m = np.interp(o.index.asi8, mod.index.asi8, mod.to_numpy(), left=np.nan, right=np.nan) if len(mod) else []
        e = (np.asarray(m) - o.to_numpy()) if len(o) else np.array([])
        e = e[np.isfinite(e)]
        no_datum = variable == "eta" and r.get("datum") == "none"
        if not len(e):
            head = "no observations in this window"
        elif no_datum:      # each series without its mean (over the whole period): only the oscillation
            head = f"no datum (each series without its mean) · RMSE {np.sqrt(np.mean(e ** 2)):.2f} {units}"
        else:
            head = f"bias {e.mean():+.2f} · RMSE {np.sqrt(np.mean(e ** 2)):.2f} {units}"
        ax.set_title(f"{st} · km {r['km_section']:.1f} · {head}", loc="left", fontsize=9, color=INK)
        ax.set_ylabel(units, color=MUTED, fontsize=9)
        _style(ax)
        ax.grid(which="minor", color="#f1f0ec", lw=0.4)
    ax = axes[-1, 0]
    ax.set_xlim(start, end)
    ax.xaxis.set_major_locator(mdates.DayLocator(interval=max(1, int(days // 32) + 1)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d"))
    ax.xaxis.set_minor_locator(mdates.HourLocator(byhour=[12]))
    ax.set_xlabel(f"day ({start:%Y-%m-%d} – {end:%Y-%m-%d})", color=MUTED, fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, loc="upper right", ncol=2)
    if title:
        fig.suptitle(title, color=INK, fontsize=13, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.5 / fig.get_figheight()))
    _save(fig, file_name)
    return fig


def summary_table(tables):
    """Cases side by side: one row per variable, station and metric of :data:`SUMMARY`, one column per output; and
    a row 'all stations' per metric with the mean (of the absolute value for bias, range and lag)."""
    parts = []
    for var, df in tables.items():
        metrics = [m for m in SUMMARY.get(var, SUMMARY[None]) if m in df]
        long = df.melt(id_vars=["output", "station"], value_vars=metrics, var_name="metric")
        wide = long.pivot_table(index=["station", "metric"], columns="output", values="value", sort=False,
                                dropna=False)
        absolute = wide.index.get_level_values("metric").str.match(r"bias|range_diff|peak_lag")
        mean = pd.concat([wide[absolute].abs(), wide[~absolute]]).groupby(level="metric", sort=False).mean()
        mean.index = pd.MultiIndex.from_product([["all stations"], mean.index], names=["station", "metric"])
        order = list(dict.fromkeys(df["station"]))
        wide = wide.reindex(pd.MultiIndex.from_product([order, metrics], names=["station", "metric"]))
        mean = mean.reindex(pd.MultiIndex.from_product([["all stations"], metrics], names=["station", "metric"]))
        block = pd.concat([wide, mean]).reset_index()
        last = block["station"] == "all stations"
        absolute = block["metric"].str.match(r"bias|range_diff|peak_lag")
        block.loc[last & absolute, "metric"] = "|" + block.loc[last & absolute, "metric"] + "|"
        block.insert(0, "variable", var)
        parts.append(block.dropna(how="all", subset=list(wide.columns)))
    return pd.concat(parts, ignore_index=True)


def _settings_file(project, out):
    """``observations_settings.json`` with the sections ``observations`` and ``external``, written only when they
    change (its date tells when)."""
    f = out / SETTINGS
    text = json.dumps({"observations": project["observations"], "external": project["external"],
                       "legend_notes": project["legend_notes"]}, sort_keys=True, indent=1, default=str)
    if not f.exists() or f.read_text(encoding="utf-8") != text:
        out.mkdir(parents=True, exist_ok=True)
        f.write_text(text, encoding="utf-8")
    return f


LEGEND = {
    "output": "Case of the project, or output of 'external'",
    "station": "Station of the observations",
    "section, km_section": "Section of the output used for the station (0 = upstream boundary) and its distance to the "
                           "mouth (km)",
    "distance_m": "Distance from the station to the centre of the section (between the banks, mean in time); empty: "
                  "located by its km",
    "located_by": "x, y: the section closest to the position of the station; km: the closest to its km",
    "n, first, last": "Observations compared (inside the period and the output) and the first and last of them",
    "datum": "Level: yes, compared as it is; none, no known zero: only what does not depend on the absolute level "
             "(oscillation, range, lag)",
    "obs_mean, model_mean": "Mean of the observations and of the model at the same instants",
    "bias, rmse": "Model − observation: mean and root mean square",
    "rmse_oscillation": "Level: RMSE of each series without its mean (the tide alone)",
    "obs_std, model_std": "Level: standard deviation (size of the tide)",
    "high_water_*, low_water_*": "Level: mean high and low water per tidal cycle, observed (obs) and model − observed "
                                 "(diff), on the cycles of the observed high waters",
    "range_obs, range_diff": "Level: mean tidal range per cycle (high water − next low water), observed and model − "
                             "observed",
    "peak_lag_h, n_peaks": "Level: mean lag from each observed peak to the closest model peak (h; positive: the model "
                           "later) and number of peaks matched",
    "corr": "Correlation of the instantaneous values",
    "*_tidal_mean": "The same with the tidal mean (centred moving mean of window_hours), which does not depend on a "
                    "shift of the clock of the observations; n_tidal_mean: hours compared",
    "sheet summary": "The main metrics of each station with the outputs side by side; 'all stations': mean of the "
                     "stations (|metric|: mean of the absolute value)",
    "sheet outputs": "Outputs compared: file, BARRIER version, period of the output and fraction of the comparison "
                     "period it covers",
}


def observation_comparison(project, force=False, verbose=True):
    """Compare the cases (and the outputs of ``external``) with the observations of the section ``observations``.

    Done again, for every output, when the observations, the stations, the sections ``observations`` or
    ``external``, an external output or the result of a case are newer than ``observations.xlsx``.

    Args:
        project (BarrierProject): Project configuration.
        force (bool): Compare again even if nothing changed.

    Returns:
        pd.DataFrame | None: Sheet ``summary`` (``None`` if the project has no ``observations``).
    """
    import matplotlib.pyplot as plt

    from ..common.tables import is_up_to_date
    from ._xlsx import write_tables

    if not project["observations"]:
        return None
    s = {**OBSERVATION_DEFAULTS, **project["observations"]}
    out = project.postprocess_dir / FOLDER
    obs_file, st_file = project.path(s["file"]), project.path(s["stations"])
    outputs = available_outputs(project, s["cases"])
    watched = [_settings_file(project, out), obs_file, st_file] + [_source(p) for p in outputs.values()]
    if not force and is_up_to_date(out / TABLE, watched):
        if verbose:
            print(f"observations: up to date ({out / TABLE})")
        return pd.read_excel(out / TABLE, sheet_name="summary")

    stations, obs = read_observations(obs_file, st_file)
    start = pd.Timestamp(s["start"]) if s["start"] else obs.index[0]
    end = pd.Timestamp(s["end"]) if s["end"] else obs.index[-1]
    tables, runs = {}, []
    for name, path in outputs.items():
        ds = read_output(path)
        dates = pd.DatetimeIndex(ds["date"].values)
        covered = max(pd.Timedelta(0), min(end, dates[-1]) - max(start, dates[0])) / (end - start)
        runs.append({"output": name, "file": Path(ds.attrs["source_file"]).name,
                     "BARRIER version": ds.attrs.get("Version", ""), "start": dates[0], "end": dates[-1],
                     "sections": ds.sizes["x"], "period_covered": round(covered, 3)})
        if covered <= 0:
            continue
        per_var, series = compare_with_observations(ds, name, stations, obs, s)
        for var, df in per_var.items():
            tables.setdefault(var, []).append(df)
            units = ds[var].attrs.get("units", "")
            for old in [out / f"{name}_{var}.png", *out.glob(f"{name}_{var}_*.png")]:     # figures of a former run
                old.unlink(missing_ok=True)
            out.mkdir(parents=True, exist_ok=True)
            for a, b, tag in figure_windows(start, end, s["figure_days"]):
                plot_observations(name, var, series[var], df, units, a, b,
                                  title=f"{name} · {ds[var].attrs.get('long_name', var)} against the observations, "
                                        f"{a:%Y-%m-%d} – {b:%Y-%m-%d}",
                                  file_name=out / f"{name}_{var}_{tag}.png")
        ds.close()
        plt.close("all")
    tables = {v: pd.concat(t, ignore_index=True) for v, t in tables.items()}
    summary = summary_table(tables) if tables else pd.DataFrame()
    notes = project["legend_notes"] or {}
    write_tables(out / TABLE, {"summary": summary, **tables, "outputs": pd.DataFrame(runs)},
                 legend={"period": f"{start:%Y-%m-%d %H:%M} – {end:%Y-%m-%d %H:%M}",
                         "observations": f"{obs_file.name}; stations: {st_file.name}", **LEGEND, **notes})
    if verbose:
        print(pd.DataFrame(runs).to_string(index=False))
        print(f"observations: {len(outputs)} outputs against {len(stations)} stations → {out}")
    return summary

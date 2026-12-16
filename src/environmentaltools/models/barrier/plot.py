"""Figures of BARRIER results: series at points, a variable along the channel in time, comparison of runs."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

from .read import nearest_sections, tidal_mean, time_step_hours

# Sequential blue ramp (light to dark) and neutral ink for text and grid
HOURLY, TIDAL_MEAN = "#86b6ef", "#104281"
BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
REF_COLOR, NEW_COLOR = "#2a78d6", "#eb6834"
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"


def _style(ax):
    ax.grid(color=GRID, lw=0.6)
    ax.tick_params(colors=MUTED, labelsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)


def _save(fig, file_name):
    if file_name:
        fig.savefig(file_name, dpi=130, facecolor=SURFACE)
        plt.close(fig)


def plot_point_series(series, ylabel, title=None, window_hours=25, file_name=None):
    """One panel per point (from the mouth on top to upstream), raw series and tidal mean, same y axis.

    Args:
        series (pd.DataFrame): Series indexed by date, one column per point
            (from :func:`~environmentaltools.models.barrier.extract_points`).
        ylabel (str): Label of the variable (e.g. ``"water level (m)"``).
        title (str | None): Figure title.
        window_hours (float | None): Window of the tidal mean; ``None`` draws only the raw series.
        file_name (str | Path | None): Save the figure here (and close it).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    dates = pd.DatetimeIndex(series.index)
    values = series.to_numpy(dtype=float)
    n = values.shape[1]
    fig, axes = plt.subplots(n, 1, figsize=(14, 1.45 * n + 1.2), sharex=True, sharey=True)
    axes = np.atleast_1d(axes)
    mean = None
    if window_hours:
        step = (dates[1] - dates[0]).total_seconds() / 3600.0 if len(dates) > 1 else 1.0
        mean = tidal_mean(values, window_hours, step)
    for k, ax in enumerate(axes):
        ax.plot(dates, values[:, k], color=HOURLY, lw=0.6, label="output")
        if mean is not None:
            ax.plot(dates, mean[:, k], color=TIDAL_MEAN, lw=1.8, label=f"tidal mean ({window_hours:g} h)")
        _style(ax)
        ax.text(0.005, 0.93, series.columns[k], transform=ax.transAxes, ha="left", va="top", fontsize=9.5,
                color=INK, bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.5))
    fig.supylabel(ylabel, color=INK, fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=10, loc="upper right", ncol=2)
    if title:
        fig.suptitle(title, color=INK, fontsize=13, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.6 / fig.get_figheight()))
    _save(fig, file_name)
    return fig


def _merged_labels(points, min_km):
    """Tick positions and labels of the points; points closer than ``min_km`` share one label."""
    ticks, labels = [], []
    for name, km in zip(points["name"], points["km_section"]):
        if ticks and km - ticks[-1] < min_km:
            labels[-1] = labels[-1].replace(" · km", f" / {name} · km")
        else:
            ticks.append(km)
            labels.append(f"{name} · km {km:g}")
    return ticks, labels


def plot_along_channel(ds, variable="S", points=None, levels=(1, 5, 10, 20), window_hours=25,
                       label="tidal-mean salinity (psu)", title=None, merge_km=2.0, file_name=None):
    """A variable in every section against time (distance to the mouth × date), with contour lines.

    With the salinity it shows how far the salt intrudes along the estuary.

    Args:
        ds (xr.Dataset): Output read with :func:`~environmentaltools.models.barrier.read_output`.
        variable (str): Variable with dimensions ``(time, x)``.
        points (pd.DataFrame | None): Points marked as dashed lines and y-axis labels
            (from :func:`~environmentaltools.models.barrier.extract_points`).
        levels (list[float] | None): Contour lines (also marked on the colour bar).
        window_hours (float | None): Tidal mean before drawing; ``None`` draws the raw output.
        label (str): Colour bar label.
        title (str | None): Figure title.
        merge_km (float): Points closer than this share one label.
        file_name (str | Path | None): Save the figure here (and close it).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    dates, km = ds["date"].values, ds["km"].values
    values = ds[variable].values
    if window_hours:
        values = tidal_mean(values, window_hours, time_step_hours(ds))
    fig, ax = plt.subplots(figsize=(14, 6.5))
    cmap = LinearSegmentedColormap.from_list("blues", BLUES)
    mesh = ax.pcolormesh(dates, km, values.T, cmap=cmap, shading="auto",
                         vmin=np.nanmin(values), vmax=np.nanmax(values))
    bar = fig.colorbar(mesh, ax=ax, pad=0.01)
    if levels:
        contours = ax.contour(dates, km, values.T, levels=list(levels), colors=INK, linewidths=0.7)
        bar.add_lines(contours)
        label = f"{label} · lines: {', '.join(map(str, levels))}"
    if points is not None:
        for k in points["km_section"]:
            ax.axhline(k, color=SURFACE, lw=0.6, ls=(0, (4, 3)))
        ticks, labels = _merged_labels(points, merge_km)
        ax.set_yticks(ticks)
        ax.set_yticklabels(labels)
    else:
        ax.set_ylabel("distance to the mouth (km)", color=INK)
    ax.set_ylim(km.max(), 0)   # mouth on top
    ax.tick_params(colors=MUTED, labelsize=8)
    bar.set_label(label, color=INK)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    if title:
        ax.set_title(title, color=INK, fontsize=13, loc="left")
    fig.tight_layout()
    _save(fig, file_name)
    return fig


def plot_comparison(ref, new, stations_km=(0, 25, 50, 85), zoom_days=None, labels=("reference", "new"),
                    window_hours=25, title=None, file_name=None):
    """Two runs at a few stations: water level over a few days and salinity (tidal mean) over the whole run.

    Each run takes its own section closest to each station, so the two can have different sections (another
    geometry); the time axis counts the days since the first common date. The salinity row is left out when an
    output has no salinity (e.g. a calibration of levels).

    Args:
        ref (xr.Dataset): Reference output.
        new (xr.Dataset): Output compared with it.
        stations_km (list[float]): Distances to the mouth of the stations (one column each).
        zoom_days (tuple[float, float] | None): Days since the first common date shown in the level row
            (default: the first four days).
        labels (tuple[str, str]): Legend of ``ref`` and ``new``.
        window_hours (float | None): Window of the tidal mean of the salinity; ``None`` draws the raw output.
        title (str | None): Figure title.
        file_name (str | Path | None): Save the figure here (and close it).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    def dates(ds):
        if "date" in ds.coords:
            return pd.DatetimeIndex(ds["date"].values)
        return pd.Timestamp("2000-01-01") + pd.to_timedelta(ds["time"].values, unit="s")

    start = max(dates(ref)[0], dates(new)[0])
    end = min(dates(ref)[-1], dates(new)[-1])
    last = (end - start) / pd.Timedelta("1D")
    zoom_days = zoom_days or (0, min(4, last))
    salinity = "S" in ref and "S" in new
    fig, axes = plt.subplots(2 if salinity else 1, len(stations_km), figsize=(4 * len(stations_km),
                             7.5 if salinity else 4), sharey="row", squeeze=False)
    for ds, color, ls, name in ((ref, REF_COLOR, "-", labels[0]), (new, NEW_COLOR, "--", labels[1])):
        d = dates(ds)
        days = ((d - start) / pd.Timedelta("1D")).to_numpy()
        keep = (days >= 0) & (days <= last)
        zoom = keep & (days >= zoom_days[0]) & (days <= zoom_days[1])
        for col, i in enumerate(nearest_sections(ds, stations_km)):
            axes[0, col].plot(days[zoom], ds["eta"].isel(x=i).values[zoom], color=color, lw=2, ls=ls, label=name)
            if salinity:
                sal = ds["S"].isel(x=i).values
                if window_hours:
                    sal = tidal_mean(sal, window_hours, time_step_hours(ds))
                axes[1, col].plot(days[keep], sal[keep], color=color, lw=2, ls=ls, label=name)
    for col, k in enumerate(stations_km):
        axes[0, col].set_title(f"km {k:g} from the mouth", color=INK, fontsize=11)
        axes[0, col].set_xlim(*zoom_days)
        for ax in axes[:, col]:
            _style(ax)
            ax.set_xlabel(f"days since {start:%Y-%m-%d}", color=MUTED, fontsize=9)
    axes[0, 0].set_ylabel(f"water level (m)\ndays {zoom_days[0]:g}-{zoom_days[1]:g}", color=INK)
    if salinity:
        axes[1, 0].set_ylabel(f"tidal-mean salinity (psu)\n{window_hours:g}-h moving mean" if window_hours
                              else "salinity (psu)", color=INK)
    handles, names = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, names, frameon=False, fontsize=10, loc="upper right", ncol=2)
    if title:
        fig.suptitle(title, color=INK, fontsize=13, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    _save(fig, file_name)
    return fig


def plot_section_parameters(along, columns=("nmann", "kh", "Sf", "beta"), labels=None, file_name=None):
    """Along-channel parameters of a case (Manning n, Kh, storage factor, β…) against the distance to the mouth.

    Args:
        along (pd.DataFrame): Along-channel table (``read_csv`` of ``along_channel_data``),
            or ``{label: table}`` to compare several cases.
        columns (list[str]): Columns drawn (one panel each; missing ones are skipped).
        labels (dict | None): Axis label of each column.
        file_name (str | Path | None): Save the figure here (and close it).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    tables = along if isinstance(along, dict) else {"": along}
    first = next(iter(tables.values()))
    columns = [c for c in columns if c in first]
    labels = {"nmann": "Manning n (s/m^1/3)", "kh": "Kh (m²/s)", "Sf": "storage factor Sf", "beta": "β",
              **(labels or {})}
    fig, axes = plt.subplots(len(columns), 1, figsize=(10, 2.2 * len(columns) + 0.6), sharex=True,
                             squeeze=False)
    for ax, col in zip(axes[:, 0], columns):
        for name, t in tables.items():
            km = (t["x"].max() - t["x"]) / 1000.0
            ax.plot(km, t[col], lw=1.6, label=name or None)
        ax.set_ylabel(labels.get(col, col), color=INK)
        _style(ax)
    axes[-1, 0].set_xlabel("distance to the mouth (km)", color=INK)
    axes[-1, 0].invert_xaxis()   # upstream on the left, mouth on the right
    if len(tables) > 1:
        axes[0, 0].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    _save(fig, file_name)
    return fig


def plot_boundaries(case_dir, file_name=None):
    """The boundary conditions of a case as BARRIER will read them, over the period of the run (and 5 % of it on each
    side, shaded, to see that the series cover it): the condition at the mouth and at the upstream boundary (a level
    or a discharge, as the case imposes) and, with salinity, the salinity of the sea and of the river (a series, or
    its constant ``value``).

    Args:
        case_dir (str | Path): Case folder (``config.yaml`` and the files it names).
        file_name (str | Path | None): Save the figure here (and close it).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    from pathlib import Path

    from .config import read_config, start_date
    from .inputs import read_csv

    case_dir = Path(case_dir)
    cfg = read_config(case_dir)
    t0 = start_date(cfg)
    run = cfg.get("run") or {}
    t1 = pd.Timestamp(run["end_date"]) if run.get("end_date") else t0 + pd.Timedelta(seconds=float(run["duration"]))

    def series(bc):
        bc = bc or {}
        if bc.get("file"):
            df = read_csv(case_dir / bc["file"])
            return pd.Series(df.iloc[:, 1].to_numpy(dtype=float),
                             index=t0 + pd.to_timedelta(df.iloc[:, 0].to_numpy(dtype=float), unit="s"))
        if bc.get("value") is not None:
            return pd.Series(float(bc["value"]), index=pd.DatetimeIndex([t0, t1]))
        return None

    hyd = (cfg.get("hydrodynamics") or {}).get("boundary_conditions") or {}

    def label(end, place):
        kind = (hyd.get(end) or {}).get("type")
        kind = {2: "elevation", 3: "discharge"}.get(kind, kind)
        what = {"elevation": "level", "discharge": "discharge"}.get(kind, f"{kind} (not a level nor a discharge)")
        return f"{what} {place}" + {"elevation": " (m)", "discharge": " (m³/s)"}.get(kind, "")

    panels = [(label("downstream", "at the mouth"), {"mouth": series(hyd.get("downstream"))}),
              (label("upstream", "upstream"), {"upstream": series(hyd.get("upstream"))})]
    sal = (cfg.get("transport") or {}).get("salinity") or {}
    if sal.get("enabled"):
        bcs = sal.get("boundary_conditions") or {}
        panels.append(("salinity (psu)", {"sea, at the mouth": series(bcs.get("downstream")),
                                          "river, upstream": series(bcs.get("upstream"))}))
    margin = 0.05 * (t1 - t0)
    w0, w1 = t0 - margin, t1 + margin
    fig, axes = plt.subplots(len(panels), 1, figsize=(11, 2.3 * len(panels) + 0.6), sharex=True, squeeze=False)
    colours = [REF_COLOR, NEW_COLOR]
    for ax, (label, lines) in zip(axes[:, 0], panels):
        drawn = [(name, s[(s.index >= w0) & (s.index <= w1)] if len(s) > 2 else s)
                 for name, s in lines.items() if s is not None]
        for (name, s), colour in zip(drawn, colours):
            ax.plot(s.index, s.to_numpy(), color=colour, lw=0.8, label=name)
        for a, b in ((w0, t0), (t1, w1)):                 # outside the run
            ax.axvspan(a, b, color=GRID, alpha=0.8, lw=0, zorder=0)
        ax.set_xlim(w0, w1)
        ax.set_ylabel(label, color=INK, fontsize=9)
        if len(drawn) > 1:
            ax.legend(fontsize=8, frameon=False, loc="upper left")
        if not drawn:
            ax.text(0.5, 0.5, "not given", transform=ax.transAxes, ha="center", color=MUTED)
        _style(ax)
    axes[0, 0].set_title(f"Boundary conditions of {case_dir.name}: run from {t0:%Y-%m-%d %H:%M} to "
                         f"{t1:%Y-%m-%d %H:%M} (outside it, shaded)", loc="left", fontsize=10, color=INK)
    fig.tight_layout()
    _save(fig, file_name)
    return fig

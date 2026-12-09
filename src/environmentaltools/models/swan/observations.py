"""The model against observations (mode ``observations`` of the analysis, block 4): to calibrate SWAN with buoys.

Set in the section ``observations`` of the project file (see ``swan_template.yaml``), with the same two tables as
the mode of BARRIER::

    observations:
      file: inputs/buoys.csv          # time and one column per station (m, s, °…); empty = no data
      stations: inputs/stations.csv   # one row per station: name (a column of file), variable (hs, tps, dir…, a
                                      # column of points.xlsx), point (an output point), note
      start: null                     # comparison period (null: the whole observations)
      end: null
      max_lag_minutes: 30             # an observation is paired with a model instant within this time
      model_series: null              # a model series made outside (e.g. rebuilt from representative states)
      variants: null                  # variants compared (null: every active variant)

The model series at the points comes from the cases with a date (``states: time``: every state is an instant), or
from ``model_series``: a table as ``points.xlsx`` (columns ``time``, ``point`` and the quantities, optionally
``variant``), e.g. the series rebuilt from representative states with
:func:`~environmentaltools.temporal.reconstruction`. Each point is taken on the finest grid where it has a result.
Each model instant is paired with the closest observation within ``max_lag_minutes``, and the metrics are those of
:func:`~environmentaltools.temporal.error_metrics` (bias, RMSE, scatter index, correlation; directions in
(−180, 180]).

Written in ``postprocess_dir/observations/``: ``observations.xlsx`` (sheet ``summary`` with the variants side by
side, ``metrics`` and ``pairs``) and ``<variant>.png`` (one row per station: the series, and model against
observed with the 1:1 line).
"""

from pathlib import Path

import numpy as np
import pandas as pd

from ...temporal.utils import error_metrics
from .postprocess import CIRCULAR, finest_points

FOLDER = "observations"
#: Defaults of the section ``observations`` of the project file.
OBSERVATION_DEFAULTS = {"file": None, "stations": None, "start": None, "end": None, "max_lag_minutes": 30,
                        "model_series": None, "variants": None}
#: Metrics of the sheet ``summary`` (the variants side by side).
SUMMARY = ["n", "bias", "rmse", "si", "corr"]


def _read(f):
    f = Path(f)
    return pd.read_excel(f) if f.suffix.lower() in (".xlsx", ".xls") else pd.read_csv(f)


def read_observations(file_name, stations_file):
    """Observations and stations of a comparison.

    Args:
        file_name (str | Path): CSV (or xlsx) with the time (first column) and one column per station.
        stations_file (str | Path): CSV (or xlsx), one row per station: ``name`` (a column of ``file_name``),
            ``variable`` (a quantity of the point results: ``hs``, ``tps``, ``dir``…), ``point`` (an output point
            of the project) and, optional, ``note``.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: Stations, and observations indexed by time (one column per station).
    """
    stations = _read(stations_file)
    missing = {"name", "variable", "point"} - set(stations.columns)
    if missing:
        raise ValueError(f"observations: the stations need the columns {sorted(missing)} ({stations_file})")
    stations[["name", "variable", "point"]] = stations[["name", "variable", "point"]].astype(str)
    obs = _read(file_name)
    obs = obs.set_index(pd.DatetimeIndex(pd.to_datetime(obs.iloc[:, 0]), name="time")).iloc[:, 1:]
    obs.columns = obs.columns.astype(str)
    absent = sorted(set(stations["name"]) - set(obs.columns))
    if absent:
        raise ValueError(f"observations: no column in {Path(file_name).name} for the stations {absent}")
    return stations.reset_index(drop=True), obs.astype(float)


def model_series(cfg, settings=None):
    """Series of the model at the output points: from ``model_series`` or from the cases with a date.

    Returns:
        pd.DataFrame: Columns ``variant``, ``time``, ``point`` and the quantities (one row per instant and point).
    """
    from .read import read_points

    s = {**OBSERVATION_DEFAULTS, **(settings or cfg["observations"] or {})}
    if s["model_series"]:
        f = cfg.path(s["model_series"])
        series = _read(f)
        if not {"time", "point"} <= set(series.columns):
            raise ValueError(f"observations: model_series {f.name} needs the columns time and point")
        if "variant" not in series:
            series["variant"] = f.stem
    else:
        pts = read_points(cfg)
        if pts.empty or "time" not in pts:
            raise ValueError("observations needs states with a date (states: time) or a model_series: the cases "
                             "have no date")
        q = next((c for c in ("hs", "tps", "dir") if c in pts), pts.columns[-1])
        series = finest_points(pts, q, cfg.grid_names)
        series["variant"] = series["variant"].fillna("model") if "variant" in series else "model"
    series["time"] = pd.to_datetime(series["time"])
    series["point"] = series["point"].astype(str)
    series["variant"] = series["variant"].astype(str)
    if s["variants"]:
        series = series[series["variant"].isin(map(str, s["variants"]))]
    return series.sort_values(["variant", "point", "time"]).reset_index(drop=True)


def compare_observations(series, stations, obs, start=None, end=None, max_lag_minutes=30):
    """The model series against the observations, station by station and variant by variant.

    Args:
        series (pd.DataFrame): Output of :func:`model_series`.
        stations, obs (pd.DataFrame): Output of :func:`read_observations`.
        start, end (str | datetime | None): Comparison period.
        max_lag_minutes (float): Largest time between a model instant and its observation.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: ``metrics`` (one row per variant and station, the metrics of
        :func:`~environmentaltools.temporal.error_metrics`) and ``pairs`` (every model instant with its
        observation).
    """
    obs = obs.loc[pd.Timestamp(start) if start else None:pd.Timestamp(end) if end else None]
    rows, pairs = [], []
    for variant, sv in series.groupby("variant", sort=False):
        for st in stations.itertuples():
            m = sv[sv["point"] == st.point]
            base = {"variant": variant, "station": st.name, "variable": st.variable, "point": st.point}
            if st.variable not in m or m.empty:
                rows.append({**base, "n": 0, "note": f"no model {st.variable} at point {st.point}"})
                continue
            m = m[["time", st.variable]].rename(columns={st.variable: "model"}).dropna().sort_values("time")
            o = obs[st.name].dropna().rename("observed").reset_index().sort_values("time")
            if start or end:
                m = m[(m["time"] >= (pd.Timestamp(start) if start else m["time"].min()))
                      & (m["time"] <= (pd.Timestamp(end) if end else m["time"].max()))]
            j = pd.merge_asof(m, o, on="time", direction="nearest",
                              tolerance=pd.Timedelta(minutes=max_lag_minutes)).dropna()
            rows.append({**base, **error_metrics(j["observed"], j["model"], circular=st.variable in CIRCULAR),
                         "note": getattr(st, "note", "") if isinstance(getattr(st, "note", ""), str) else ""})
            pairs.append(j.assign(**base))
    metrics = pd.DataFrame(rows)
    pairs = pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame(
        columns=["time", "model", "observed", "variant", "station", "variable", "point"])
    return metrics, pairs[["variant", "station", "variable", "point", "time", "observed", "model"]]


def summary_table(metrics):
    """The variants side by side: one row per station, one column per metric and variant."""
    m = metrics[metrics["n"] > 0]
    if m.empty:
        return pd.DataFrame()
    s = m.pivot_table(index=["station", "variable", "point"], columns="variant", values=SUMMARY, sort=False,
                      dropna=False)
    variants = list(dict.fromkeys(m["variant"]))
    s = s.reindex(columns=[(k, v) for v in variants for k in SUMMARY])   # each variant with its metrics together
    s.columns = [f"{v} {k}" for k, v in s.columns]
    return s


def plot_observations(pairs, variant, obs=None, file_name=None):
    """One row per station: the observed and model series, and model against observed with the 1:1 line.

    Args:
        pairs (pd.DataFrame): Output of :func:`compare_observations`.
        variant (str): Variant drawn.
        obs (pd.DataFrame | None): Observations (:func:`read_observations`): the whole observed series is drawn
            over the period of the model; without them, only the observations paired with the model.
    """
    import matplotlib.pyplot as plt

    from .plot import QUANTITY_LABELS

    p = pairs[pairs["variant"] == variant]
    stations = list(dict.fromkeys(p["station"]))
    colour = plt.rcParams["axes.prop_cycle"].by_key()["color"][0]
    fig, axs = plt.subplots(len(stations), 2, figsize=(13, 3.2 * len(stations)), squeeze=False,
                            gridspec_kw={"width_ratios": [3, 1]})
    for (ax, bx), name in zip(axs, stations):
        s = p[p["station"] == name]
        q = s["variable"].iloc[0]
        label = QUANTITY_LABELS.get(q, q)
        if obs is not None and name in obs:
            o = obs[name].loc[s["time"].min() - pd.Timedelta(hours=1):s["time"].max() + pd.Timedelta(hours=1)]
            ax.plot(o.index, o.to_numpy(), "-", lw=0.8, color="0.15", label="observed")
        else:
            ax.plot(s["time"], s["observed"], "o", ms=3, color="0.15", label="observed")
        ax.plot(s["time"], s["model"], "o-", ms=4, lw=1.2, color=colour, label=variant)
        ax.set_ylabel(label)
        ax.set_title(f"{name} (point {s['point'].iloc[0]})", fontsize=10, loc="left")
        ax.grid(color="0.9", lw=0.6)
        ax.legend(fontsize=8, frameon=False, loc="upper right")
        lo = min(s["observed"].min(), s["model"].min())
        hi = max(s["observed"].max(), s["model"].max())
        pad = 0.05 * (hi - lo if hi > lo else 1.0)
        bx.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="0.6", lw=1)
        bx.scatter(s["observed"], s["model"], s=12, color=colour, edgecolor="white", linewidth=0.4)
        bx.set_xlim(lo - pad, hi + pad)
        bx.set_ylim(lo - pad, hi + pad)
        bx.set_aspect("equal")
        bx.set_xlabel("observed")
        bx.set_ylabel(variant)
        bx.grid(color="0.9", lw=0.6)
    fig.tight_layout()
    if file_name is not None:
        fig.savefig(file_name, dpi=120, bbox_inches="tight")
    return fig


def write_observations(cfg, out, finished, done, force):
    """Mode ``observations`` of :func:`~environmentaltools.models.swan.postprocess`."""
    from ..common.tables import is_up_to_date, write_tables
    from .postprocess import _settings_file

    s = {**OBSERVATION_DEFAULTS, **(cfg["observations"] or {})}
    if not s["file"] or not s["stations"]:
        raise ValueError("observations: give 'file' and 'stations'")
    folder = out / FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    inputs = [cfg.path(s["file"]), cfg.path(s["stations"])] + ([cfg.path(s["model_series"])] if s["model_series"]
                                                              else [])
    f = folder / "observations.xlsx"
    sources = [_settings_file(folder, "observations", {"observations": s, "cases": finished}), *inputs, *done]
    if not force and is_up_to_date(f, sources):
        return [{"output": f"{FOLDER}/{f.name}", "status": "up to date"}]
    stations, obs = read_observations(*inputs[:2])
    metrics, pairs = compare_observations(model_series(cfg, s), stations, obs, s["start"], s["end"],
                                          s["max_lag_minutes"])
    write_tables(f, {"summary": summary_table(metrics).reset_index(), "metrics": metrics, "pairs": pairs},
                 legend={
                     "summary": "The variants side by side, one row per station",
                     "n": f"Model instants with an observation within {s['max_lag_minutes']} min",
                     "bias, rmse": "Mean of model − observed, and its root mean square (directions in (−180, 180])",
                     "si": "Scatter index: RMSE of the differences without their bias / mean observed value",
                     "corr": "Correlation (Pearson); not for directions",
                     "model": "From the cases with a date (states: time), or model_series; each point on the finest "
                              "grid where it has a result",
                 })
    rows = [{"output": f"{FOLDER}/{f.name}", "status": f"written ({int(metrics['n'].sum())} pairs)"}]
    import matplotlib
    import matplotlib.pyplot as plt

    matplotlib.use("Agg")
    for variant in dict.fromkeys(pairs["variant"]):
        fig = plot_observations(pairs, variant, obs, folder / f"{variant}.png")
        plt.close(fig)
        rows.append({"output": f"{FOLDER}/{variant}.png", "status": "written"})
    return rows

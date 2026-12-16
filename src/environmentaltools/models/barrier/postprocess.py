"""Analysis of the results of a BARRIER project (block 4 of ``barrier.yaml``), in three modes.

Each mode has its section in the project file (see ``barrier_template.yaml``) and its folder in
``postprocess_dir``; a mode without its section is not done. The outputs of the section ``external`` (other BARRIER
runs, by name) are used like a case in the three.

- ``extract`` (any variable at any point): ``extract/<output>/`` gets ``timeseries.xlsx`` (one sheet per variable,
  one column per point; the points used; the boundary forcings), ``timeseries_<variable>.png`` (raw series and tidal
  mean) and ``along_channel_<variable>.png`` (the variable in every section against time). The points are given by
  their km (distance to the mouth: the closest section) or by their section, or ``all`` (every section); with
  ``format: csv``, one CSV per variable instead of the xlsx, and ``figures: false`` leaves the figures out. Several
  extractions, each with its name and options, go in ``extract/<name>/<output>/``; ``enabled: false`` keeps one in
  the project file without doing it.
- ``compare`` (pairs of outputs): ``compare/<a>_vs_<b>.xlsx`` (differences a − b per variable and per section) and
  ``.png`` (level and salinity at a few stations); every case against a ``reference``, and/or the ``pairs`` listed.
  The two outputs can have different sections (another geometry): b is then interpolated in km to the sections of a.
- ``observations`` (the cases against observed series, to calibrate): ``observations/``; see
  :mod:`~environmentaltools.models.barrier.observations`.

Each mode does only what is pending: an output (or pair) is done again when its result, or the section of its mode,
is newer than what it wrote (the section is kept in ``<mode>/<mode>_settings.json``).
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .read import COMPARE_TOLERANCES, compare, extract_points, read_output

#: Modes of the analysis, in the order ``postprocess`` does them.
MODES = ("extract", "compare", "observations")
TIMESERIES = "timeseries.xlsx"   # written last: marks an output as extracted
#: Defaults of the section ``extract``.
EXTRACT_DEFAULTS = {"enabled": True, "points": None, "points_columns": {"name": "name", "km": "km", "section": "section"},
                    "variables": ["eta", "S"], "forcings": True, "window_hours": 25,
                    "along_channel": {"variable": "S", "levels": [1, 5, 10, 20]}, "figures": True,
                    "format": "xlsx", "cases": None}
EXTRACT_FORMATS = ("xlsx", "csv")
MAX_PANELS = 40                  # more points than this: no figure of the series (one panel per point)
#: Defaults of the section ``compare``.
COMPARE_DEFAULTS = {"reference": None, "pairs": None, "tolerances": None, "stations_km": None, "zoom_days": None,
                    "window_hours": 25}
EXTRACT_KEYS, COMPARE_KEYS = set(EXTRACT_DEFAULTS), set(COMPARE_DEFAULTS)


def _settings_file(folder, section):
    """``<folder>/<folder name>_settings.json`` with the section of the mode, written only when it changes: its date
    tells when the settings last changed, whatever else changed in the project file."""
    f = folder / f"{folder.name}_settings.json"
    text = json.dumps(section, sort_keys=True, indent=1, default=str)
    if not f.exists() or f.read_text(encoding="utf-8") != text:
        folder.mkdir(parents=True, exist_ok=True)
        f.write_text(text, encoding="utf-8")
    return f


def _with_suffix(stem, suffix):
    """``stem`` + ``suffix``: a case name can have dots (``001_manning_x1.1``), which ``Path.with_suffix`` cuts."""
    return Path(f"{stem}{suffix}")


def _is_up_to_date(output, sources):
    from ..common.tables import is_up_to_date

    return is_up_to_date(output, sources)


def external_outputs(project):
    """``{name: path}`` of the outputs of the section ``external`` (NetCDF files or result folders)."""
    out = {name: project.path(f) for name, f in (project["external"] or {}).items()}
    missing = {n: str(p) for n, p in out.items() if not p.exists()}
    if missing:
        raise FileNotFoundError(f"external: not found {missing} (paths relative to the project file)")
    return out


def available_outputs(project, names=None):
    """``{name: path}`` of the cases with a result and the outputs of ``external``: those of ``names`` (in that
    order), or every case with a result followed by every external output."""
    externals = external_outputs(project)
    out = {}
    for name in names or project.case_names + list(externals):
        if name in externals:
            out[name] = externals[name]
        elif (project.results_dir / name / "done.json").exists():
            out[name] = project.results_dir / name
    return out


def _source(path):
    """The file whose date marks a new result: ``done.json`` of a results folder, or the NetCDF itself."""
    path = Path(path)
    return path / "done.json" if path.is_dir() else path


def extractions(project):
    """Extractions of the section ``extract``: ``{None: settings}`` for one extraction (its options directly under
    ``extract``), or ``{name: settings}`` for several, each with its name (folder ``extract/<name>/``)."""
    e = project["extract"] or {}
    if not e:
        return {}
    if set(e) & EXTRACT_KEYS:
        return {None: e}
    return {name: (v or {}) for name, v in e.items()}


def load_points(project, settings=None):
    """Points of an extraction as a DataFrame with columns ``name`` and ``km`` and/or ``section``.

    ``points`` can be a file (xlsx or csv), ``{name: km}``, ``{name: {km: …}}`` or ``{name: {section: …}}``, a
    list of ``{name, km}`` / ``{name, section}``, or ``all`` (every section of each output; see
    :func:`all_sections`). The columns of a file are mapped with ``points_columns`` (e.g.
    ``{name: nombre, km: km_desde_desembocadura}``); other columns are kept.

    Args:
        project (BarrierProject): Project configuration.
        settings (dict | None): The extraction; default, the section ``extract`` when it has one extraction.

    Returns:
        pd.DataFrame | str | None: The points, ``"all"``, or ``None`` if there are none.
    """
    if settings is None:
        settings = next(iter(extractions(project).values()), {})
    s = {**EXTRACT_DEFAULTS, **settings}
    pts = s.get("points")
    if not pts:
        return None
    if isinstance(pts, str) and pts.strip().lower() == "all":
        return "all"
    if isinstance(pts, str):
        f = project.path(pts)
        df = pd.read_excel(f) if f.suffix.lower() in (".xlsx", ".xls") else pd.read_csv(f)
        cols = {**EXTRACT_DEFAULTS["points_columns"], **(s.get("points_columns") or {})}
        df = df.rename(columns={v: k for k, v in cols.items()})
    elif isinstance(pts, dict):
        df = pd.DataFrame([{"name": n, **(v if isinstance(v, dict) else {"km": v})} for n, v in pts.items()])
    else:
        df = pd.DataFrame(pts)
    if "name" not in df or not ({"km", "section"} & set(df.columns)):
        raise ValueError("extract: points need 'name' and 'km' or 'section' (see points_columns)")
    return df.dropna(subset=["name"]).reset_index(drop=True)


def all_sections(ds):
    """Every section of an output as points: ``name`` ``S000``, ``S001``… (0 = upstream boundary) and ``section``."""
    n = ds.sizes["x"]
    width = max(3, len(str(n - 1)))
    return pd.DataFrame({"name": [f"S{i:0{width}d}" for i in range(n)], "section": range(n)})


def _marker(settings):
    """File written last by an extraction: ``timeseries.xlsx``, or ``points.csv`` with ``format: csv``."""
    return "points.csv" if settings.get("format") == "csv" else TIMESERIES


def _label(ds, var):
    a = ds[var].attrs
    name = a.get("long_name", var)
    return f"{name} ({a['units']})" if a.get("units") else name


def _stations(ds, stations_km):
    """Default stations of the comparison figure: four sections from the mouth to 80 % of the channel."""
    if stations_km:
        return list(stations_km)
    return list(np.round(np.linspace(0, 0.8 * float(ds["km"].max()), 4)))


def extract_output(ds, label, out_dir, points=None, settings=None, legend_notes=None):
    """Series at points and figures of one BARRIER output (mode ``extract``).

    Args:
        ds (xr.Dataset): Output read with :func:`~environmentaltools.models.barrier.read_output`.
        label (str): Name of the output (titles).
        out_dir (str | Path): Output folder (created if needed).
        points (pd.DataFrame | str | None): Columns ``name`` and ``km`` and/or ``section`` (see :func:`load_points`),
            or ``"all"`` (every section).
        settings (dict | None): The extraction (defaults of :data:`EXTRACT_DEFAULTS`): ``format`` ``xlsx``
            (``timeseries.xlsx``) or ``csv`` (``timeseries_<variable>.csv``, ``forcings.csv``, ``legend.csv`` and,
            last, ``points.csv``); ``figures: false`` writes no figure.
        legend_notes (dict | None): Extra lines for the legend.
    """
    import matplotlib.pyplot as plt

    from ._xlsx import write_tables
    from .plot import plot_along_channel, plot_point_series

    s = {**EXTRACT_DEFAULTS, **(settings or {})}
    if s["format"] not in EXTRACT_FORMATS:
        raise ValueError(f"extract: format is one of {EXTRACT_FORMATS}")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    source = Path(ds.attrs.get("source_file", "")).name
    if isinstance(points, str) and points == "all":
        points = all_sections(ds)
    variables = [v for v in s["variables"] if v in ds]
    along = s.get("along_channel") or {}
    wh = s.get("window_hours")
    pts = None if points is None else extract_points(ds, points, [])[0]
    if s["figures"] and along.get("variable") in ds:
        var = along["variable"]
        plot_along_channel(ds, var, pts if pts is not None and len(pts) <= MAX_PANELS else None,
                           along.get("levels"), wh,
                           label=f"{'tidal-mean ' if wh else ''}{_label(ds, var)}",
                           title=f"{_label(ds, var).capitalize()} along the channel · {label}",
                           file_name=out_dir / f"along_channel_{var}.png")
    if points is None or not variables:   # no points: leave the marker anyway so the output counts as extracted
        info = pd.DataFrame({"item": ["output"], "value": [source]})
        if s["format"] == "csv":
            info.to_csv(out_dir / _marker(s), index=False)
        else:
            write_tables(out_dir / TIMESERIES, {"info": info})
        plt.close("all")
        return
    pts, series = extract_points(ds, points, variables)
    if s["figures"] and len(pts) <= MAX_PANELS:
        for var in variables:
            plot_point_series(series[var], _label(ds, var), f"{_label(ds, var).capitalize()} · {label}", wh,
                              file_name=out_dir / f"timeseries_{var}.png")
    tables = {var: series[var] for var in variables}
    forcing_legend = {}
    if s.get("forcings", True):
        tables["forcings"] = boundary_forcings(ds)
        forcing_legend = {
            "forcings": "Discharge and level at the two boundaries at each output time, read from the output: the "
                        "one imposed at each end equals its series, the other one is what the flow gives (the "
                        "first time is the initial state)",
            "Q_upstream": f"Discharge at the upstream boundary, section 0 (m³/s; km {float(ds['km'].values[0]):g} "
                          "to the mouth)",
            "eta_upstream": "Free surface elevation at the upstream boundary, section 0 (m)",
            "Q_mouth": "Discharge at the mouth, last section (m³/s, positive towards the sea)",
            "eta_mouth": f"Free surface elevation at the mouth, last section (m; km {float(ds['km'].values[-1]):g})",
        }
    csv = s["format"] == "csv"
    legend = {
        **{v: f"{_label(ds, v)} at each point and output time" + (f" (timeseries_{v}.csv)" if csv else "")
           for v in variables},
        **forcing_legend,
        "date": f"Date and time (start of the simulation: {ds.attrs.get('time_offset', '')})",
        "columns": "One per point: 'name (km to the mouth of the section used)'",
        "points": "Points asked for (by km or by section) and section of the model used",
        "km": "km to the mouth asked for (the closest section is used); empty: asked by section",
        "section, km_section": "Section used (0 = upstream boundary, last = mouth) and its km to the mouth",
        "utm_x, utm_y": "Centre of the section (mean of both banks and of time), coordinates of the model",
        "output": f"{source} (BARRIER {ds.attrs.get('Version', '')})", **(legend_notes or {})}
    if csv:
        for name, df in tables.items():
            df.to_csv(out_dir / (f"timeseries_{name}.csv" if name in variables else f"{name}.csv"),
                      index_label="date", float_format="%.6g")
        pd.DataFrame({"item": list(legend), "description": list(legend.values())}).to_csv(
            out_dir / "legend.csv", index=False)
        pts.to_csv(out_dir / _marker(s), index=False)            # last: marks the output as extracted
    else:
        write_tables(out_dir / TIMESERIES, {**{k: v.round(4).reset_index() for k, v in tables.items()},
                                            "points": pts},
                     legend={(f"sheet {k}" if k in tables or k == "points" else k): v for k, v in legend.items()})
    plt.close("all")


def compare_outputs(new, ref, labels, file_stem, settings=None, legend_notes=None):
    """Compare two BARRIER outputs (mode ``compare``): ``<file_stem>.xlsx`` and ``<file_stem>.png``.

    Args:
        new (xr.Dataset): Output compared (``a`` of the pair).
        ref (xr.Dataset): Output it is compared with (``b``); differences are ``a − b``.
        labels (tuple[str, str]): Names of ``a`` and ``b``.
        file_stem (str | Path): Path of the files without extension.
        settings (dict | None): Section ``compare`` of the project (defaults of :data:`COMPARE_DEFAULTS`).
        legend_notes (dict | None): Extra lines for the legend sheet.

    Returns:
        pd.DataFrame: Summary per variable (see :func:`~environmentaltools.models.barrier.compare`).
    """
    import matplotlib.pyplot as plt

    from ._xlsx import write_tables
    from .plot import plot_comparison

    s = {**COMPARE_DEFAULTS, **(settings or {})}
    a, b = labels
    file_stem = Path(file_stem)
    file_stem.parent.mkdir(parents=True, exist_ok=True)
    summary, sections = compare(ref, new, s.get("tolerances") or COMPARE_TOLERANCES)
    runs = pd.DataFrame({"item": ["a", "output a", "b", "output b", "BARRIER version a", "BARRIER version b",
                                  "sections a, b", "time steps compared"],
                         "value": [a, Path(new.attrs.get("source_file", "")).name, b,
                                   Path(ref.attrs.get("source_file", "")).name, new.attrs.get("Version", ""),
                                   ref.attrs.get("Version", ""), f"{new.sizes['x']}, {ref.sizes['x']}",
                                   int(summary["steps"].iloc[0])]})
    write_tables(_with_suffix(file_stem, ".xlsx"), {"summary": summary, "per_section": sections, "runs": runs},
                 legend={
                     "rmse": f"Root mean square difference ({a} − {b}) over every section and common time step",
                     "max_abs_diff": "Largest absolute difference in any section and time step",
                     "tolerance": "Largest difference taken as 'equal'",
                     "within_tolerance": "True if max_abs_diff <= tolerance",
                     "nan_steps_new": f"Time steps with some NaN in {a} (should be 0)",
                     "steps": "Time steps compared (the dates of both outputs)",
                     "sections": f"same: both outputs have the same sections; interpolated in km: {b} is "
                                 f"interpolated in distance to the mouth to the sections of {a}",
                     "sheet per_section": f"RMSE of each variable in each section of {a} (km to the mouth)",
                     "sheet runs": "Outputs and BARRIER versions compared", **(legend_notes or {})})
    plot_comparison(ref, new, _stations(new, s.get("stations_km")), s.get("zoom_days"), labels=(b, a),
                    window_hours=s.get("window_hours"), title=f"{a} vs {b}", file_name=_with_suffix(file_stem, ".png"))
    plt.close("all")
    return summary


def boundary_forcings(ds):
    """Discharge and level at the two boundaries of a BARRIER output: the upstream boundary and the mouth.

    At each end BARRIER imposes one of them, the discharge or the level (usually the discharge at the first
    section, ``x = 0``, and the level at the last one, the mouth): the output there reproduces the imposed series at
    the output times (interpolated between its input values), and the other one is what the flow gives. The first
    output time is the initial state.

    Args:
        ds (xr.Dataset): Output read with :func:`~environmentaltools.models.barrier.read_output`.

    Returns:
        pd.DataFrame: Indexed by ``date``, columns ``Q_upstream`` (m³/s), ``eta_upstream`` (m), ``Q_mouth`` (m³/s)
        and ``eta_mouth`` (m).
    """
    dates = pd.DatetimeIndex(ds["date"].values, name="date")
    return pd.DataFrame({"Q_upstream": ds["Q"].isel(x=0).values, "eta_upstream": ds["eta"].isel(x=0).values,
                         "Q_mouth": ds["Q"].isel(x=-1).values, "eta_mouth": ds["eta"].isel(x=-1).values},
                        index=dates)


def extract(project, cases=None, force=False):
    """Mode ``extract``: series at the points and figures of every output (cases with a result and ``external``)
    that is new or changed, for each extraction of the section ``extract``.

    Args:
        project (BarrierProject): Project configuration.
        cases (list[str] | None): Only these outputs.
        force (bool): Extract again every output.

    Returns:
        pd.DataFrame: One row per extraction and output: ``mode``, ``output`` (``<extraction>/<output>`` when the
        extractions have names), ``status`` (done / up to date / no result; one row ``disabled`` for an extraction
        with ``enabled: false``).
    """
    rows = []
    for ext, settings in extractions(project).items():
        s = {**EXTRACT_DEFAULTS, **settings}
        if not s["enabled"]:                         # kept in the project file, not done
            rows.append({"mode": "extract", "output": f"{ext}/*" if ext else "*", "status": "disabled"})
            continue
        folder = project.postprocess_dir / "extract"
        if ext:
            folder = folder / ext
        points = load_points(project, settings)
        watched = [_settings_file(folder, {"extract": settings, "legend_notes": project["legend_notes"]}),
                   project.path(s["points"]) if isinstance(points, pd.DataFrame) and isinstance(s["points"], str)
                   else None]
        names = cases or s["cases"] or project.case_names + list(project["external"] or {})
        outputs = available_outputs(project, names)
        for name in names:
            row = {"mode": "extract", "output": f"{ext}/{name}" if ext else name}
            if name not in outputs:
                rows.append({**row, "status": "no result"})
                continue
            out = folder / name
            if not force and _is_up_to_date(out / _marker(s), watched + [_source(outputs[name])]):
                rows.append({**row, "status": "up to date"})
                continue
            with read_output(outputs[name]) as ds:
                extract_output(ds, name, out, points, s, project["legend_notes"])
            rows.append({**row, "status": "done"})
    return pd.DataFrame(rows)


def comparison_pairs(project):
    """Pairs ``(a, b)`` of the section ``compare``: every case (other than b) against ``reference``, then
    ``pairs``, without repeating one."""
    s = {**COMPARE_DEFAULTS, **project["compare"]}
    pairs = []
    if s["reference"]:
        pairs += [(c, s["reference"]) for c in project.case_names if c != s["reference"]]
    pairs += [tuple(p) for p in s["pairs"] or []]
    return list(dict.fromkeys(pairs))


def compare_pairs(project, cases=None, force=False):
    """Mode ``compare``: compare the pairs of outputs of the section ``compare`` that are new or changed.

    Args:
        project (BarrierProject): Project configuration.
        cases (list[str] | None): Only the pairs with one of these outputs.
        force (bool): Compare again every pair.

    Returns:
        pd.DataFrame: One row per pair: ``mode``, ``output`` (``a vs b``), ``status`` (done / up to date / no
        result) and, when done, the RMSE of each variable.
    """
    s = {**COMPARE_DEFAULTS, **project["compare"]}
    folder = project.postprocess_dir / "compare"
    watched = [_settings_file(folder, {"compare": project["compare"], "legend_notes": project["legend_notes"]})]
    pairs = [p for p in comparison_pairs(project) if not cases or set(p) & set(cases)]
    outputs = available_outputs(project, list(dict.fromkeys(n for p in pairs for n in p)))
    rows = []
    for a, b in pairs:
        row = {"mode": "compare", "output": f"{a} vs {b}"}
        if a not in outputs or b not in outputs:
            rows.append({**row, "status": "no result"})
            continue
        stem = folder / f"{a}_vs_{b}"
        if not force and _is_up_to_date(_with_suffix(stem, ".xlsx"),
                                        watched + [_source(outputs[a]), _source(outputs[b])]):
            rows.append({**row, "status": "up to date"})
            continue
        with read_output(outputs[a]) as da, read_output(outputs[b]) as db:
            summary = compare_outputs(da, db, (a, b), stem, s, project["legend_notes"])
        rows.append({**row, "status": "done", **{f"rmse_{v}": r for v, r in zip(summary["variable"], summary["rmse"])}})
    return pd.DataFrame(rows)


def postprocess(project, cases=None, force=False, verbose=True, mode=None):
    """Analyse the results of a project: the modes of block 4 that the project sets, or only ``mode``.

    Args:
        project (BarrierProject): Project configuration.
        cases (list[str] | None): Only these outputs (``extract``) or the pairs with one of them (``compare``);
            ``observations`` always compares its own list.
        force (bool): Do everything again.
        verbose (bool): Print what was done.
        mode (str | None): ``extract``, ``compare`` or ``observations``; ``None``: every mode with its section.

    Returns:
        pd.DataFrame: One row per output or pair: ``mode``, ``output``, ``status`` and, for the pairs, the RMSE of
        each variable.
    """
    from .observations import FOLDER, TABLE, observation_comparison

    if mode not in (None, *MODES):
        raise ValueError(f"postprocess: unknown mode '{mode}'; use one of {MODES}")
    if mode and not project[mode]:
        raise ValueError(f"postprocess {mode}: the project has no section '{mode}'")
    frames = []
    for m in (mode,) if mode else MODES:
        if not project[m]:
            continue
        if m == "extract":
            frames.append(extract(project, cases, force))
        elif m == "compare":
            frames.append(compare_pairs(project, cases, force))
        else:
            table = project.postprocess_dir / FOLDER / TABLE
            before = table.stat().st_mtime if table.exists() else None
            observation_comparison(project, force=force, verbose=False)
            after = table.stat().st_mtime if table.exists() else None
            frames.append(pd.DataFrame([{"mode": "observations", "output": "all",
                                         "status": "up to date" if before == after else "done"}]))
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["mode", "output", "status"])
    if verbose:
        if len(df):
            print(df.to_string(index=False))
        print(f"Results in {project.postprocess_dir}/<mode>/" if len(df) else
              "postprocess: the project has none of the sections extract, compare, observations")
    return df

"""Automatic postprocessing of a SWAN project, block 4 of the project file: one section per mode.

``postprocess_dir`` is the output folder. Each call only does what is pending:

- ``convergence.xlsx`` (always, the check of the runs): one row per case and grid (accuracy reached,
  iterations, SWAN's errors and warnings, minutes), see :func:`~environmentaltools.models.swan.summary`;
- ``extract/`` (section ``extract``): ``points.xlsx`` (or ``points.csv``) with every finished case × grid ×
  output point (the output quantities, the sea state and its date), see
  :func:`~environmentaltools.models.swan.read_points`, and ``maps/<case>.png``, the saved maps of the cases of
  ``extract: maps: cases`` (a state without variant, e.g. ``storm``, stands for that state in every active
  variant);
- ``compare/`` (section ``compare``): every active variant against ``reference`` (and the ``pairs``):
  ``<a>_vs_<b>.xlsx`` (differences a − b per sea state and point, on the finest grid of each point, and a
  summary per point), ``<a>_vs_<b>.png`` (a against b) and, for the states of ``compare: maps``, maps of the
  difference;
- ``observations/`` (section ``observations``): the model series at the points (cases with a date, or a series
  made outside) against observed series, see :mod:`~environmentaltools.models.swan.observations`.

A mode is written again when there are new results, or when its section or the ``outputs`` section changed; other
changes of the project file (a new sea state, a variant, the runs) leave it as it is. The settings each one was
made with are kept in ``_settings_<name>.json`` of its folder.
"""

import json
import warnings

import numpy as np
import pandas as pd

from ..common.tables import is_up_to_date, write_tables
from .read import _cases, read_points, summary

#: Quantities compared by default (columns of :func:`read_points`).
COMPARE_QUANTITIES = ["hs", "tps", "dir"]
#: Circular quantities: their difference is taken in (−180, 180].
CIRCULAR = {"dir", "pdir"}


def _settings_file(folder, name, settings):
    """``folder/_settings_<name>.json`` with ``settings``, written only when they change: its date tells when they
    last changed."""
    f = folder / f"_settings_{name}.json"
    text = json.dumps(settings, sort_keys=True, indent=1, default=str)
    if not f.exists() or f.read_text(encoding="utf-8") != text:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text, encoding="utf-8")
    return f


def map_cases(cfg, names=None):
    """Cases of the map figures: ``extract: maps: cases`` (or ``names``) with every name without variant
    (a state, e.g. ``storm``) replaced by that state in every active variant (``base/storm``, ``komen1/storm``…).

    Returns:
        list[str]: Case names (``<variant>/<state>``, or ``<state>`` without variants).
    """
    if names is None:
        names = ((cfg["extract"] or {}).get("maps") or {}).get("cases")
    out = []
    for name in map(str, names or []):
        if "/" in name or not cfg.variant_names:
            out.append(name)
        else:
            out += [f"{v}/{name}" for v in cfg.variant_names]
    return out


def compare_pairs(cfg):
    """Pairs ``(a, b)`` of variants compared by ``compare``: every active variant against ``reference``, then
    ``pairs``."""
    c = cfg["compare"] or {}
    ref = c.get("reference")
    out = [(v, str(ref)) for v in cfg.variant_names if ref is not None and v != str(ref)]
    out += [(str(a), str(b)) for a, b in (c.get("pairs") or []) if (str(a), str(b)) not in out]
    return out


def finest_points(points, quantity, grids=None):
    """Each case and point on the finest grid where it has a result: the last of ``grids`` (computation order: a
    nested grid after its parent) with ``quantity`` not empty.

    Args:
        points (pd.DataFrame): Output of :func:`~environmentaltools.models.swan.read_points`.
        quantity (str): Column that must have a value.
        grids (list[str] | None): Grids in computation order (``cfg.grid_names``); ``None``: as they appear.

    Returns:
        pd.DataFrame: One row per case and point.
    """
    p = points[points[quantity].notna()].copy()
    order = {g: k for k, g in enumerate(grids or list(dict.fromkeys(p["grid"])))}
    rank = p["grid"].map(order)
    return p[rank == rank.groupby([p["case"], p["point"]]).transform("max")]


def compare_variants(points, a, b, quantities=None, grids=None):
    """Differences between two variants, state by state and point by point.

    Each point is taken on the finest grid where it has a result (the last of ``grids``, in computation order:
    a nested grid before its parent), the same for both variants.

    Args:
        points (pd.DataFrame): Output of :func:`~environmentaltools.models.swan.read_points`.
        a, b (str): Variants (``a − b``; ``b`` is the reference).
        quantities (list[str] | None): Columns compared (default :data:`COMPARE_QUANTITIES`, those present).
        grids (list[str] | None): Grids in computation order (``cfg.grid_names``); ``None``: as they appear.

    Returns:
        tuple[pd.DataFrame, pd.DataFrame]: ``summary`` (one row per point and quantity: largest absolute
        difference and its state, mean difference, largest relative difference) and ``cases`` (one row per state
        and point: grid, date when the states have one, ``<q>_<b>``, ``<q>_<a>`` and ``<q>_diff``).
    """
    quantities = [q for q in (quantities or COMPARE_QUANTITIES) if q in points]
    if not quantities:
        raise ValueError(f"None of the compared quantities is in the results (columns: {list(points.columns)})")
    p = finest_points(points[points["variant"].astype(str).isin([a, b])], quantities[0], grids)
    keys = ["state", "point"]
    A = p[p["variant"].astype(str) == a].set_index(keys)
    B = p[p["variant"].astype(str) == b].set_index(keys)
    both = A.index.intersection(B.index)
    if not len(both):
        raise ValueError(f"No state and point with results in both variants '{a}' and '{b}'")
    cases = pd.DataFrame(index=both)
    cases["grid"] = A.loc[both, "grid"]
    if "time" in A:
        cases["time"] = A.loc[both, "time"]
    rows = []
    for q in quantities:
        va, vb = A.loc[both, q].astype(float), B.loc[both, q].astype(float)
        d = va - vb
        if q in CIRCULAR:
            d = (d + 180.0) % 360.0 - 180.0
        cases[f"{q}_{b}"], cases[f"{q}_{a}"], cases[f"{q}_diff"] = vb, va, d
        rel = (d / vb.abs().where(vb.abs() > 0)) if q not in CIRCULAR else pd.Series(np.nan, index=both)
        for point, dd in d.groupby(level="point"):
            k = dd.abs().idxmax()
            rows.append({"point": point, "quantity": q, "max_abs_diff": abs(dd.loc[k]), "state_of_max": k[0],
                         "mean_diff": dd.mean(), "max_rel_diff": rel.loc[dd.index].abs().max(),
                         "states": len(dd)})
    return pd.DataFrame(rows), cases.reset_index()


def _write_extract(cfg, out, finished, done, force):
    """Mode ``extract``: points table and map figures."""
    ex = cfg["extract"] or {}
    folder = out / "extract"
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    fmt = ex.get("format", "xlsx")
    if fmt not in ("xlsx", "csv"):
        raise ValueError(f"extract: format must be xlsx or csv (got {fmt})")
    sources = [_settings_file(folder, "tables", {"outputs": cfg["outputs"], "cases": finished,
                                                 "grids": ex.get("grids"), "format": fmt}),
               cfg.cases_dir / "_common" / "points.csv", *done]
    f = folder / f"points.{fmt}"
    if cfg["outputs"].get("points") is None:
        rows.append({"output": f"extract/{f.name}", "status": "no output points"})
    elif force or not is_up_to_date(f, sources):
        pts = read_points(cfg, grids=ex.get("grids"))
        if fmt == "csv":
            pts.to_csv(f, index=False)
        else:
            write_tables(f, {"points": pts}, legend={
                "case, state, variant": "Case (sea state × variant)",
                "grid": "Grid of the result (the same point is given in every grid that contains it)",
                "point": "Output point (outputs: points of the project file)",
                "output columns": f"SWAN output quantities: {', '.join(cfg['outputs']['point_quantities'])} "
                                  "(hs: significant wave height, tps: peak period, dir: mean direction, nautical…)",
                "state columns": "Sea state of the case at the boundary (Hs, Tp, Dir, Vv, DirV…) and its date "
                                 "(time) when the states have one",
            })
        rows.append({"output": f"extract/{f.name}",
                     "status": f"written ({len(pts)} rows, {pts['case'].nunique()} cases)"})
    else:
        rows.append({"output": f"extract/{f.name}", "status": "up to date"})

    maps = ex.get("maps") or {}
    maps_settings = _settings_file(folder, "maps", {"outputs": cfg["outputs"], "maps": maps})
    finished = set(finished)
    for case in map_cases(cfg):
        f = folder / "maps" / f"{case}.png"
        name = f"extract/maps/{case}.png"
        if case not in finished:
            rows.append({"output": name, "status": "no result"})
            continue
        if not force and is_up_to_date(f, [cfg.results_dir / case / "done.json", maps_settings]):
            rows.append({"output": name, "status": "up to date"})
            continue
        try:
            import matplotlib
            import matplotlib.pyplot as plt

            matplotlib.use("Agg")
            from .plot import plot_case_maps

            f.parent.mkdir(parents=True, exist_ok=True)
            plot_case_maps(cfg, case, quantity=maps.get("quantity"), file_name=f)
            plt.close("all")
            rows.append({"output": name, "status": "written"})
        except FileNotFoundError as exc:      # maps kept only on the computing machine (store: archive)
            rows.append({"output": name, "status": f"map not here: {exc}"[:120]})
    return rows


def _write_compare(cfg, out, finished, done, force):
    """Mode ``compare``: every pair of variants, tables, figure and difference maps."""
    c = cfg["compare"] or {}
    folder = out / "compare"
    pairs = compare_pairs(cfg)
    if not pairs:
        return [{"output": "compare/", "status": "no pairs (compare: reference or pairs; it needs variants)"}]
    folder.mkdir(parents=True, exist_ok=True)
    settings = _settings_file(folder, "compare", {"compare": c, "outputs": cfg["outputs"], "cases": finished})
    finished = set(finished)
    quantities = c.get("quantities") or COMPARE_QUANTITIES
    maps = c.get("maps") or {}
    rows, pts = [], None
    import matplotlib
    import matplotlib.pyplot as plt

    matplotlib.use("Agg")
    from .plot import plot_compare, plot_compare_maps

    for a, b in pairs:
        f = folder / f"{a}_vs_{b}.xlsx"
        name = f"compare/{f.name}"
        sources = [settings, *[cfg.results_dir / x / "done.json" for x in finished if x.split("/")[0] in (a, b)]]
        if not force and is_up_to_date(f, sources):
            rows.append({"output": name, "status": "up to date"})
        else:
            if pts is None:
                pts = read_points(cfg)
            if pts.empty:
                rows.append({"output": name, "status": "no point results"})
                continue
            try:
                summ, cases = compare_variants(pts, a, b, quantities, cfg.grid_names)
            except ValueError as exc:
                rows.append({"output": name, "status": str(exc)[:120]})
                continue
            write_tables(f, {"summary": summ, "cases": cases}, legend={
                "summary": f"One row per point and quantity: largest |{a} − {b}| and the state where it is, mean "
                           "difference, largest relative difference (|diff| / reference; not for directions)",
                "cases": f"One row per sea state and point: the value of each variant and {a} − {b} (directions in "
                         "(−180, 180] degrees)",
                "grid": "Each point on the finest grid where it has a result (a nested grid before its parent)",
            })
            plot_compare(cases, a, b, file_name=folder / f"{a}_vs_{b}.png")
            plt.close("all")
            rows.append({"output": name, "status": f"written ({len(cases)} state × point)"})
        for state in map(str, maps.get("cases") or []):
            ca, cb = f"{a}/{state}", f"{b}/{state}"
            fm = folder / "maps" / f"{a}_vs_{b}_{state}.png"
            mname = f"compare/maps/{fm.name}"
            if ca not in finished or cb not in finished:
                rows.append({"output": mname, "status": "no result"})
                continue
            if not force and is_up_to_date(fm, [settings, cfg.results_dir / ca / "done.json",
                                                cfg.results_dir / cb / "done.json"]):
                rows.append({"output": mname, "status": "up to date"})
                continue
            try:
                fm.parent.mkdir(parents=True, exist_ok=True)
                plot_compare_maps(cfg, ca, cb, quantity=maps.get("quantity") or "hs", file_name=fm)
                plt.close("all")
                rows.append({"output": mname, "status": "written"})
            except FileNotFoundError as exc:  # maps kept only on the computing machine (store: archive)
                rows.append({"output": mname, "status": f"map not here: {exc}"[:120]})
    return rows


def postprocess(cfg, force=False, verbose=True):
    """Block 4 of the project file: ``convergence.xlsx`` and the modes with a section (``extract``, ``compare``,
    ``observations``).

    Args:
        cfg (SwanConfig): Configuration.
        force (bool): Write everything again.

    Returns:
        pd.DataFrame: What was done (``output``, ``status``).
    """
    out = cfg.postprocess_dir
    out.mkdir(parents=True, exist_ok=True)
    finished = _cases(cfg)
    done = [cfg.results_dir / c / "done.json" for c in finished]
    if not done:
        if verbose:
            print("No finished cases yet")
        return pd.DataFrame(columns=["output", "status"])
    rows = []
    f = out / "convergence.xlsx"
    if force or not is_up_to_date(f, [_settings_file(out, "convergence", {"cases": finished}), *done]):
        conv = summary(cfg)
        write_tables(f, {"convergence": conv}, legend={
            "accuracy": "Percentage of wet nodes that met the accuracy criterion (NUM ACCUR) in the last iteration",
            "iterations": "Iterations done",
            "minutes": "Run time of the grid",
            "errors": "Errors reported in PRINT (error, severe, terminating): with MAXERR=2 SWAN computes in spite "
                      "of errors of level 2",
            "warnings": "Warnings reported in PRINT",
            "messages": "The distinct errors and warnings of PRINT (read PRINT_<grid> in results/<case>)",
        })
        rows.append({"output": f.name, "status": f"written ({len(conv)} rows)"})
    else:
        rows.append({"output": f.name, "status": "up to date"})
    from .observations import write_observations

    for mode, write in (("extract", _write_extract), ("compare", _write_compare),
                        ("observations", write_observations)):
        section = cfg[mode]
        if section is not None and section.get("enabled", True) is not False:
            rows += write(cfg, out, finished, done, force)
    df = pd.DataFrame(rows)
    if verbose:
        print(df.to_string(index=False))
        print(f"Results in {out}")
    return df


def _legacy_postprocess(raw, file_name=None):
    """A project file with the section ``postprocess: maps:`` (before the modes): its maps go to
    ``extract: maps:``, with a warning. Removed in version 4.0."""
    old = raw.pop("postprocess", None)
    if old is None:
        return raw
    warnings.warn("the section 'postprocess' of the project file is now 'extract' (postprocess: maps: → extract: "
                  "maps:); it is read as such until version 4.0", DeprecationWarning, stacklevel=3)
    print(f"Note: {file_name or 'the project file'}: 'postprocess: maps:' is now 'extract: maps:' (read as such)")
    if "extract" not in raw and (old or {}).get("maps") is not None:
        raw["extract"] = {"maps": old["maps"]}
    return raw

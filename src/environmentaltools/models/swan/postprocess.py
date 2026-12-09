"""Automatic postprocessing of a SWAN project: tables of all the cases and map figures of chosen cases.

Set in the ``postprocess`` section of the project file (``postprocess_dir`` is the output
folder). Each call only does what is pending:

- ``points.xlsx``: every finished case × grid × output point (the output quantities and the sea
  state of the case), see :func:`~environmentaltools.models.swan.read_points`;
- ``convergence.xlsx``: one row per case and grid (accuracy reached, iterations, errors, minutes),
  see :func:`~environmentaltools.models.swan.summary`;
- ``maps/<case>.png``: the saved maps of the cases listed in ``postprocess: maps: cases`` (a
  state without variant, e.g. ``storm``, stands for that state in every active variant).

The two tables are written again when there are new results, when the list of finished cases or the ``outputs``
section changed; a map figure when its case was run again or the ``outputs`` or ``postprocess`` sections changed.
Other changes of the project file (a new sea state, a variant, the runs) leave them as they are. The settings they
were made with are kept in ``postprocess_dir/_settings_tables.json`` and ``_settings_maps.json``.
"""

import json
from pathlib import Path

import pandas as pd

from ..common.tables import is_up_to_date, write_tables
from .read import _cases, read_points, summary


def _settings_file(cfg, name, settings):
    """``postprocess_dir/_settings_<name>.json`` with ``settings``, written only when they change: its date tells
    when they last changed."""
    f = cfg.postprocess_dir / f"_settings_{name}.json"
    text = json.dumps(settings, sort_keys=True, indent=1, default=str)
    if not f.exists() or f.read_text(encoding="utf-8") != text:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text, encoding="utf-8")
    return f


def map_cases(cfg, names=None):
    """Cases of the map figures: ``postprocess: maps: cases`` (or ``names``) with every name without variant
    (a state, e.g. ``storm``) replaced by that state in every active variant (``base/storm``, ``komen1/storm``…).

    Returns:
        list[str]: Case names (``<variant>/<state>``, or ``<state>`` without variants).
    """
    if names is None:
        names = (cfg["postprocess"].get("maps") or {}).get("cases")
    out = []
    for name in map(str, names or []):
        if "/" in name or not cfg.variant_names:
            out.append(name)
        else:
            out += [f"{v}/{name}" for v in cfg.variant_names]
    return out


def postprocess(cfg, force=False, verbose=True):
    """Write the tables of all the finished cases and the map figures of the chosen cases.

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
    rows = []
    if not done:
        if verbose:
            print("No finished cases yet")
        return pd.DataFrame(columns=["output", "status"])
    sources = [_settings_file(cfg, "tables", {"outputs": cfg["outputs"], "cases": finished}),
               cfg.cases_dir / "_common" / "points.csv", *done]
    maps_settings = _settings_file(cfg, "maps", {"outputs": cfg["outputs"], "postprocess": cfg["postprocess"]})

    f = out / "points.xlsx"
    if (cfg["outputs"].get("points") is not None) and (force or not is_up_to_date(f, sources)):
        pts = read_points(cfg)
        write_tables(f, {"points": pts}, legend={
            "case, state, variant": "Case (sea state × variant)",
            "grid": "Grid of the result (the same point is given in every grid that contains it)",
            "point": "Output point (outputs: points of the project file)",
            "output columns": f"SWAN output quantities: {', '.join(cfg['outputs']['point_quantities'])} "
                              "(hs: significant wave height, tps: peak period, dir: mean direction, nautical…)",
            "state columns": "Sea state of the case at the boundary (Hs, Tp, Dir, Vv, DirV…)",
        })
        rows.append({"output": f.name, "status": f"written ({len(pts)} rows, {pts['case'].nunique()} cases)"})
    else:
        rows.append({"output": f.name, "status": "up to date" if f.exists() else "no output points"})

    f = out / "convergence.xlsx"
    if force or not is_up_to_date(f, sources):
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

    maps = (cfg["postprocess"].get("maps") or {})
    finished = set(finished)
    for case in map_cases(cfg):
        f = out / "maps" / f"{case}.png"
        if case not in finished:
            rows.append({"output": f"maps/{case}.png", "status": "no result"})
            continue
        if not force and is_up_to_date(f, [cfg.results_dir / case / "done.json", maps_settings]):
            rows.append({"output": f"maps/{case}.png", "status": "up to date"})
            continue
        try:
            import matplotlib
            import matplotlib.pyplot as plt

            matplotlib.use("Agg")
            from .plot import plot_case_maps

            f.parent.mkdir(parents=True, exist_ok=True)
            plot_case_maps(cfg, case, quantity=maps.get("quantity"), file_name=f)
            plt.close("all")
            rows.append({"output": f"maps/{case}.png", "status": "written"})
        except FileNotFoundError as exc:      # maps kept only on the computing machine (store: archive)
            rows.append({"output": f"maps/{case}.png", "status": f"map not here: {exc}"[:120]})
    df = pd.DataFrame(rows)
    if verbose:
        print(df.to_string(index=False))
        print(f"Results in {out}")
    return df

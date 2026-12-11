"""Batch execution of prepared SWAN cases (resumable; nested grids run in sequence)."""

import json
import os
import shutil
import time
from datetime import datetime
from pathlib import Path

import pandas as pd

from ..common.execution import describe_return_code, library_environment, run_process
from .cases import COMMON, case_folders

EXECUTABLES = ["swan_omp.exe", "swan.exe", "swan_omp", "swan"]


def case_diagnostics(folder, grids):
    """What to look at in a finished case: the grids that did not converge and SWAN's errors and warnings.

    Args:
        folder (Path): Folder with the ``PRINT_<grid>`` files of the case.
        grids (list[str]): Grids of the case, in computation order.

    Returns:
        tuple[str, dict]: A note for the screen (``""`` when there is nothing to look at), e.g. ``"inner: not
        converged (96.2 % < 97 %), 1 SWAN warning"``, and ``{grid: read_print(...)}``.
    """
    from .read import read_print

    notes, info = [], {}
    for g in grids:
        p = Path(folder) / f"PRINT_{g}"
        if not p.exists():
            continue
        d = info[g] = read_print(p)
        parts = []
        if not d["converged"]:
            known = d["accuracy"] == d["accuracy"]                     # not NaN
            parts.append(f"not converged ({d['accuracy']:.1f} % < {d['required']:g} %)" if known
                         else "no accuracy line in PRINT")
        for n, kind in ((d["errors"], "error"), (d["warnings"], "warning")):
            if n:
                parts.append(f"{n} SWAN {kind}{'s' if n > 1 else ''}")
        if parts:
            notes.append(f"{g}: " + ", ".join(parts))
    return "; ".join(notes), info


def _report_diagnostics(diagnostics):
    """Summary at the end of :func:`run`: cases not converged and the SWAN messages, most frequent first."""
    from collections import Counter

    if not diagnostics:
        return
    n = len(diagnostics)
    not_converged = [c for c, info in diagnostics.items() if any(not d["converged"] for d in info.values())]
    if not_converged:
        print(f"Warning: {len(not_converged)} of {n} cases did not converge (e.g. {not_converged[0]}): see "
              "convergence.xlsx of postprocess (calm states often reach the iteration limit with good results)")
    msgs = Counter((m, g) for info in diagnostics.values() for g, d in info.items() for m in d["messages"])
    with_msgs = sum(any(d["messages"] for d in info.values()) for info in diagnostics.values())
    if msgs:
        print(f"Warning: SWAN messages in {with_msgs} of {n} cases (read PRINT_<grid> in results/<case>):")
        for (m, g), k in msgs.most_common(8):
            print(f"   {k} × {m} ({g})")


def swan_executable(cfg):
    """SWAN executable: the environment variable ``SWAN_EXE``, else the configured path (or list of paths,
    e.g. one per computer: the first that exists), else, with ``executable: auto``, the first
    ``swan_omp.exe``/``swan.exe`` found in ``search_dirs`` (Delft3D ships SWAN in ``…\\x64\\swan\\bin``
    or ``kernels\\x64\\bin``) or on the PATH."""
    from ..common.execution import resolve_executable

    exe = cfg["executable"]
    given = [cfg.path(e) for e in exe] if isinstance(exe, (list, tuple)) else (
        None if exe in (None, "auto") else cfg.path(exe))
    if given is not None and not isinstance(given, list) and not given.exists() and not os.environ.get("SWAN_EXE"):
        raise FileNotFoundError(f"SWAN executable not found: {given}")      # a single configured path must exist
    return resolve_executable(given, "SWAN_EXE", EXECUTABLES, cfg["search_dirs"], model="SWAN")


def is_done(cfg, case):
    return (cfg.results_dir / case / "done.json").exists()


def _remove_empty(folder):
    """Remove the empty folders under ``folder`` and ``folder`` itself if it is left empty (failed cases stay)."""
    folder = Path(folder)
    if not folder.is_dir():
        return
    for d in sorted((p for p in folder.rglob("*") if p.is_dir()), key=lambda p: len(p.parts), reverse=True):
        if not any(d.iterdir()):
            d.rmdir()
    if not any(folder.iterdir()):
        folder.rmdir()


def run(cfg, filter=None, cases=None, threads=None, force=False, variants=None, verbose=True):
    """Run the prepared cases that are not finished yet.

    For each case: copy the case and the ``_common`` files to ``run_dir`` (a local
    disk; default ``results_dir/_run``, removed when its cases finish), run every grid in order (``INPUT_<k>_<grid>`` → ``INPUT``; ``PRINT`` →
    ``PRINT_<grid>``), stop if a grid fails, and copy the outputs (tables,
    spectra, PRINT, Errfile, screen logs, INPUT files) to ``results_dir/<case>``.
    An executable that cannot be started (e.g. a build for another system) fails
    the case like any other error; if the first case fails, the batch stops.
    Maps with ``store: archive`` are moved to ``archive_dir/<case>`` instead (heavy
    files kept only on the computing machine). With ``outputs: figures:``, a PNG of
    every saved map is drawn on the computing machine and copied to the results.
    A ``done.json`` marks finished cases; ``results_dir/run_log.csv`` keeps one
    line per case. With variants, only the cases of the active variants
    (``active_variants`` of the project file, or ``variants``) are run.

    Args:
        cfg (SwanConfig): Configuration.
        filter (str | None): Run only cases whose name contains this text.
        cases (list[str] | None): Run only these cases.
        threads (int | None): OpenMP threads (default: ``threads`` of the YAML or all cores).
        force (bool): Run again cases that are already finished (``done.json`` is replaced).
        variants (list[str] | None): Run only the cases of these variants (default: the active ones).

    Returns:
        pd.DataFrame: Log of this execution.
    """
    exe = swan_executable(cfg)
    env = library_environment(exe, threads=threads or cfg["threads"])
    root, res_root = cfg.cases_dir, cfg.results_dir
    run_root = cfg.path(cfg["run_dir"]) if cfg["run_dir"] else res_root / "_run"
    timeout = cfg["timeout_hours"] * 3600 if cfg["timeout_hours"] else None
    todo = case_folders(root)
    if cfg["variants"]:                                  # only the active variants (or those asked for)
        keep = set(variants or cfg.variant_names)
        unknown = keep - set(map(str, cfg["variants"]))
        if unknown:
            raise ValueError(f"Unknown variants {sorted(unknown)} (known: {list(cfg['variants'])})")
        todo = [c for c in todo if "/" in c and c.split("/")[0] in keep]
    if filter:
        todo = [c for c in todo if filter in c]
    if cases:
        todo = [c for c in todo if c in set(cases)]
    pending = todo if force else [c for c in todo if not is_done(cfg, c)]
    if verbose:
        print(f"SWAN: {exe}\nCases: {len(todo)} | pending: {len(pending)} | run folder: {run_root}")

    log, diagnostics = [], {}
    for k, case in enumerate(pending, 1):
        meta = json.loads((root / case / "case.json").read_text())
        wd = run_root / case
        if wd.exists():
            shutil.rmtree(wd)
        shutil.copytree(root / case, wd)
        for f in (root / COMMON).iterdir():
            shutil.copy2(f, wd / f.name)
        row = {"case": case, "start": datetime.now().isoformat(timespec="seconds")}
        ok = True
        for st in meta["stages"]:
            g = st["grid"]
            shutil.copy2(wd / st["input"], wd / "INPUT")
            for f in ("PRINT", "Errfile", "norm_end"):
                (wd / f).unlink(missing_ok=True)
            t0 = time.time()
            try:
                rc = run_process(exe, wd, env, wd / f"screen_{g}.log", timeout)
            except OSError as exc:   # e.g. "Exec format error": a build for another system (a Linux build on macOS)
                row["error"] = (f"SWAN could not be started ({exc.strerror}): {exe}. Is it built for this computer? "
                                "Give one executable per computer (a list) or set SWAN_EXE")
                ok = False
                break
            row[f"min_{g}"] = round((time.time() - t0) / 60, 2)
            row[f"rc_{g}"] = describe_return_code(rc)
            for f in ("PRINT", "Errfile"):
                if (wd / f).exists():
                    (wd / f).replace(wd / f"{f}_{g}")
            expected = [v for v in meta["outputs"][g].values() if v]
            ok = all((wd / f).exists() for f in expected) and (wd / f"PRINT_{g}").exists()
            if not ok:
                row["error"] = f"grid {g}: missing outputs (return code {row[f'rc_{g}']})"
                break
        res = res_root / case
        if res.exists():                                        # a re-run replaces all previous results
            shutil.rmtree(res)
        res.mkdir(parents=True)
        archived = {f"map_{g}.tab" for g in (cfg["outputs"].get("maps") or {}) if cfg.map_store(g) == "archive"}
        for f in wd.iterdir():
            if f.name in archived:
                continue
            if f.name.endswith((".tab", ".sp2", ".log")) and not f.name.startswith("nest_") or \
                    f.name.startswith(("PRINT_", "Errfile_", "INPUT_")) or f.name == "case.json":
                shutil.copy2(f, res / f.name)
        if ok and archived:
            arch = cfg.archive_dir / case
            arch.mkdir(parents=True, exist_ok=True)
            for name in archived:
                if (wd / name).exists():
                    shutil.copy2(wd / name, arch / name)
        if ok and cfg["outputs"].get("figures"):
            try:
                from .plot import plot_case_maps
                import matplotlib
                matplotlib.use("Agg")
                plot_case_maps(cfg, case, folder=wd, file_name=res / f"maps_{case.replace('/', '_')}.png")
            except Exception as exc:                            # a figure never stops the batch
                row["figure_error"] = str(exc)[:200]
        row["ok"] = ok
        note = ""
        if ok:
            note, diagnostics[case] = case_diagnostics(res, [s["grid"] for s in meta["stages"]])
            row["notes"] = note
        if ok:
            (res / "done.json").write_text(json.dumps(row, indent=1))
            if not cfg["keep_run_dir"]:
                shutil.rmtree(wd, ignore_errors=True)
        log.append(row)
        if verbose:
            times = ", ".join(f"{s['grid']} {row.get('min_' + s['grid'], '-')} min" for s in meta["stages"])
            print(f"[{k}/{len(pending)}] {case}: {'OK' if ok else 'FAILED – ' + row['error']} ({times})"
                  + (f" – {note}" if note else ""))
        if not ok and k == 1:
            print(f"The first case failed: check screen_*.log and PRINT_* in {wd}")
            break
    _remove_empty(run_root)                              # finished cases leave their variant folders empty
    if verbose:
        _report_diagnostics(diagnostics)
    df = pd.DataFrame(log)
    if len(df):
        f = res_root / "run_log.csv"
        df.to_csv(f, mode="a", header=not f.exists(), index=False)
        _update_overview(cfg, verbose)
    return df


def _update_overview(cfg, verbose=True):
    """Write the overview again after running, so that its column ``result`` says which cases are finished."""
    from .cases import write_overview

    if not (cfg.cases_dir / "cases.csv").exists() or not cfg.overview_file.exists():
        return
    try:
        write_overview(cfg)
    except PermissionError:                             # open in Excel (Windows)
        if verbose:
            print(f"Note: {cfg.overview_file} is open; its column 'result' was not updated")

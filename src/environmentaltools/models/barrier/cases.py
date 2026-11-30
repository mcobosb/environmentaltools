"""Creation of BARRIER cases: a copy of a base case with changes, one by one or as project variants."""

import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

from ..swan.config import deep_merge
from .config import check_config, input_files, read_config, write_config
from .inputs import read_csv, set_section_parameter, write_csv


def create_case(case_dir, base, config=None, along_channel=None, files=None, overwrite=False):
    """Create a case folder from a base case, optionally changing its configuration and inputs.

    Args:
        case_dir (str | Path): New case folder.
        base (str | Path): Base case folder (``config.yaml`` + input files).
        config (dict | None): Changes to ``config.yaml``, merged into it
            (e.g. ``{"hydrodynamics": {"courant_number": 0.2}}``).
        along_channel (dict | None): Changes to the along-channel parameters,
            ``{column: kwargs of set_section_parameter}`` (e.g.
            ``{"nmann": {"scale": 1.1}, "kh": {"points": [[0, 10], [50000, 300]], "sigma": 50}}``).
        files (dict | None): Input files replaced by others, ``{name in the case: source file}``.
        overwrite (bool): Replace ``case_dir`` if it exists.

    Returns:
        Path: The case folder.
    """
    case_dir, base = Path(case_dir), Path(base)
    if not (base / "config.yaml").exists():
        raise FileNotFoundError(f"No config.yaml in the base case {base}")
    if case_dir.exists():
        if not overwrite:
            raise FileExistsError(f"{case_dir} already exists (overwrite=True to replace it)")
        shutil.rmtree(case_dir)
    shutil.copytree(base, case_dir)
    if config:
        write_config(deep_merge(read_config(case_dir), config), case_dir)
    for name, src in (files or {}).items():
        shutil.copy2(src, case_dir / name)
    if along_channel:
        f = case_dir / read_config(case_dir)["geometry"]["along_channel_file"]
        table = read_csv(f)
        for column, kwargs in along_channel.items():
            table = set_section_parameter(table, column, **(kwargs or {}))
        write_csv(table, f)
    return case_dir


#: Files written by :func:`prepare` in each case folder (not part of the case itself).
CASE_EXTRAS = ("variant.json", "base_signature.txt", "section_parameters.png")
#: Columns of ``along_channel_data`` summarised by :func:`cases_overview`.
SECTION_COLUMNS = ["nmann", "kh", "Sf", "beta"]


def folder_signature(folder, skip=CASE_EXTRAS):
    """SHA-1 of the names and contents of the files of a case folder, without the files added by :func:`prepare`."""
    from ..common.tables import folder_signature as signature

    return signature(folder, skip)


def _sha1(path):
    return hashlib.sha1(Path(path).read_bytes()).hexdigest()


def _changed(case_dir, variant, base_sig, files=None):
    """Why an existing case folder no longer matches its entry of the list (``None`` if it does).

    ``files`` (``{name in the case: source file}``): the replacement files of the entry; a case is also out of date
    when one of them changed after the case was created (same name in the list, new content).
    """
    saved = case_dir / "variant.json"
    # compared as JSON text: in Python True == 1, so the dicts would not tell `dry_bed: true` from `dry_bed: 1`
    canon = lambda d: json.dumps(d, sort_keys=True)     # noqa: E731
    if not saved.exists() or canon(json.loads(saved.read_text())) != canon(json.loads(json.dumps(variant, default=str))):
        return "changed in the list"
    sig = case_dir / "base_signature.txt"
    if not sig.exists() or sig.read_text() != base_sig:
        return "the base case changed"
    for name, src in (files or {}).items():
        copy = case_dir / name
        if not copy.exists() or not Path(src).exists() or _sha1(copy) != _sha1(src):
            return f"the file {name} changed"
    return None


def _along_channel(case_dir):
    return read_csv(Path(case_dir) / read_config(case_dir)["geometry"]["along_channel_file"])


#: Columns of a new cases table: the names of barrier.yaml (see
#: :data:`~environmentaltools.models.barrier.config.CASE_COLUMNS`), in the order of its sections.
TEMPLATE_COLUMNS = ["case", "description"] + [f"simulation.{k}" for k in (
    "end", "courant_number", "timestep", "salinity", "river_salinity")] + [f"parameters.{k}" for k in (
    "nmann", "nmann_scale", "kh", "kh_scale", "Sf", "Sf_scale", "beta", "beta_scale")] + ["executable"]


def cases_to_table(cases):
    """Cases as written in a project file (``{case: {config, along_channel, files}}``) → cases table.

    Returns:
        pd.DataFrame: One row per case, one column per change (see
        :func:`~environmentaltools.models.barrier.config.read_cases_table`).
    """
    def flat(d, prefix):
        out = {}
        for k, v in (d or {}).items():
            key = f"{prefix}{k}"
            if isinstance(v, dict) and v:
                out.update(flat(v, key + "."))
            else:
                out[key] = json.dumps(v) if isinstance(v, (list, dict)) else v
        return out

    rows = []
    for name, c in cases.items():
        row = {"case": name, **flat(c.get("config"), ""), **flat(c.get("along_channel"), "along_channel.")}
        row.update({f"files.{k}": v for k, v in (c.get("files") or {}).items()})
        rows.append(row)
    df = pd.DataFrame(rows)
    return df if len(df.columns) > 1 else df.reindex(columns=["case"])


def write_cases_table(file_name, cases=None, descriptions=None):
    """Write a cases table (Excel) to fill in: the given cases, or an example to start from.

    Args:
        file_name (str | Path): Output ``.xlsx``.
        cases (dict | None): Cases as in a project file; ``None`` writes an example row and the
            usual columns (:data:`TEMPLATE_COLUMNS`).
        descriptions (dict | None): ``{case: text}`` for the ``description`` column.

    Returns:
        Path: The written file.
    """
    from ._xlsx import write_tables

    from .config import CASE_COLUMNS

    if cases:
        table = cases_to_table(cases)
        table.insert(1, "description", [(descriptions or {}).get(c, "") for c in table["case"]])
    else:
        table = pd.DataFrame([{"case": "base_case", "description": "the base case without changes"},
                              {"case": "001_manning_x1.1", "description": "Manning n of every section × 1.1",
                               "parameters.nmann_scale": 1.1}], columns=TEMPLATE_COLUMNS)
    legend = {
        "use": "One row per case: the base case with the changes of its row; the first row, base_case, without "
               "changes. An empty cell means 'as in the base case'. Each column is a key of a section of "
               "barrier.yaml: simulation.<key> or parameters.<key>. After editing, run prepare (it only redoes what "
               "changed)",
        "case": "Name of the case (also the name of its folder): base_case first, then the others numbered in the "
                "order they are run, 001_name, 002_name…",
        "description": "Free text (ignored), as any column starting with '_'",
        **{col: text for col, (_, text) in CASE_COLUMNS.items()},
        "config.<path in config.yaml>": "Any option of BARRIER, as under 'config' of the sections simulation and "
                                         "parameters of barrier.yaml; add the column to the right, e.g. "
                                         "config.transport.salinity.boundary_conditions.downstream.inflow_mixing_alpha "
                                         "or config.transport.salinity.kh_discharge_exponent (only with a BARRIER "
                                         "build that has it: BARRIER ignores an unknown option without a warning)",
        "advanced: along_channel.<column>.<option>": "Section parameters with every option of set_section_parameter: "
                                                     "value, scale (a number or [[km, factor], …]), add, points, steps, "
                                                     "sigma (Gaussian smoothing, in sections), file (csv next to this "
                                                     "table, used as points), coordinate ('km' = km from the mouth; "
                                                     "'x' = m from the upstream boundary, the default)",
        "advanced: files.<name in the case>": "File that replaces that input of the base case as it is (BARRIER "
                                              "format, relative to this table), e.g. files.tides.csv = tides_2010.csv",
    }
    return write_tables(Path(file_name), {"cases": table}, legend=legend)


def prepare(project, overwrite=False, overview=True, figures=True, verbose=True):
    """Create (or update) one case folder per case of a project in ``cases_dir``.

    Each case is a copy of ``base_case`` with the changes of its entry. A case whose
    entry, base case or replacement files (``files``) changed since it was created is created again and its result is
    marked as pending (its ``done.json`` is removed), so :func:`run` runs it again.
    Unchanged cases are kept as they are.

    The run of each case is named after it (``run.name`` of its ``config.yaml``: the names of its NetCDF and log),
    unless its changes give one. A case created before this rule keeps its name: a new name alone does not make it
    out of date.

    In each case folder it also writes ``variant.json`` (its changes),
    ``base_signature.txt`` (fingerprint of the base case it comes from) and, with
    ``figures``, ``section_parameters.png`` (n, Kh, Sf and β of the case against the base).
    With ``overview``, the base case and all the cases side by side are written to
    ``project.overview_file`` (see :func:`cases_overview`) to review them before running.
    Settings known to give a wrong result (:func:`~environmentaltools.models.barrier.config.check_config`) are
    printed as warnings, also without ``verbose``.

    Args:
        project (BarrierProject): Project configuration.
        overwrite (bool): Create every case again, changed or not.
        overview (bool): Write the overview Excel file.
        figures (bool): Draw ``section_parameters.png`` in new cases.

    Returns:
        pd.DataFrame: Manifest (``case``, ``folder``, ``status``: created / updated / kept,
        ``changes``), also written as ``cases_dir/cases.csv``.
    """
    if project.cases_file is not None and not project.cases_file.exists():
        write_cases_table(project.cases_file)
        if verbose:
            print(f"Created the cases table {project.cases_file} with two example cases: review it (add rows or "
                  "columns) and run prepare (or all) again")
        if not project["variants"]:
            return pd.DataFrame(columns=["case", "folder", "status", "changes"])
    root = project.cases_dir
    root.mkdir(parents=True, exist_ok=True)
    base_sig = folder_signature(project.base_case)
    base_along = _along_channel(project.base_case) if figures else None
    rows, problems = [], {}
    for name, v in project["variants"].items():
        case_dir = root / name
        status = "created"
        files = {k: project.path(f) for k, f in (v.get("files") or {}).items()}
        if case_dir.exists():
            why = "overwrite" if overwrite else _changed(case_dir, v, base_sig, files)
            if why is None:
                status = "kept"
            else:
                status = "updated"
                (project.results_dir / name / "done.json").unlink(missing_ok=True)
                if verbose:
                    print(f"{name}: {why} → created again; its result is pending")
        if status != "kept":
            # the run takes the name of the case (its NetCDF and log), unless the case gives one
            config = deep_merge({"run": {"name": name}}, v.get("config"))
            create_case(case_dir, project.base_case, config, v.get("along_channel"), files, overwrite=True)
            (case_dir / "variant.json").write_text(json.dumps(v, indent=1, default=str))
            (case_dir / "base_signature.txt").write_text(base_sig)
        if figures and (status != "kept" or not (case_dir / "section_parameters.png").exists()):
            import matplotlib.pyplot as plt

            from .plot import plot_section_parameters

            plot_section_parameters({"base case": base_along, name: _along_channel(case_dir)},
                                    file_name=case_dir / "section_parameters.png")
            plt.close("all")
        rows.append({"case": name, "folder": str(case_dir), "status": status,
                     "changes": json.dumps(v, default=str)})
        for msg in check_config(read_config(case_dir)):
            problems.setdefault(msg, []).append(name)
        if verbose:
            print(f"{name}: {status}")
    for msg, names in problems.items():
        print(f"Warning: {msg} (cases: {', '.join(names)})")
    others = sorted(p.name for p in root.iterdir() if p.is_dir() and p.name not in project["variants"])
    if others and verbose:
        print(f"Folders no longer in the list (not removed): {', '.join(others)}")
    df = pd.DataFrame(rows)
    df.to_csv(root / "cases.csv", index=False)
    if overview:
        write_overview(project)
        if verbose:
            print(f"Review before running: {project.overview_file}")
    return df


def _flatten(d):
    from ..common.tables import flatten

    return {k: "" if v == "" else str(v) for k, v in flatten(d).items()}


def _file_hashes(case_dir):
    return {k: hashlib.sha1(p.read_bytes()).hexdigest() if p.is_file() else None
            for k, p in input_files(case_dir).items()}


def cases_overview(project):
    """The base case and every prepared case side by side, to review them before running.

    Returns:
        dict: Three DataFrames with a ``base`` column and one column per case:
        ``parameters`` (the BARRIER build, ``(executable)``, and every value of ``config.yaml``, one row per key),
        ``files`` (input
        files; ``(DIFFERENT)`` when the content is not that of the base case) and
        ``section_parameters`` (min, mean and max along the channel of n, Kh, Sf and β).
    """
    folders = {"base": project.base_case, **{n: project.cases_dir / n for n in project.case_names
                                             if (project.cases_dir / n / "config.yaml").exists()}}
    flat = {n: _flatten(read_config(d)) for n, d in folders.items()}
    keys = list(dict.fromkeys(k for f in flat.values() for k in f))
    parameters = pd.DataFrame({"parameter": keys, **{n: [f.get(k, "") for k in keys] for n, f in flat.items()}})
    exe_row = {"parameter": "(executable)", "base": "(project)",
               **{n: project["variants"][n].get("executable") or "(project)" for n in list(folders)[1:]}}
    parameters = pd.concat([pd.DataFrame([exe_row]), parameters], ignore_index=True)

    base_hashes = _file_hashes(project.base_case)
    rows = []
    for key, path in input_files(project.base_case).items():
        row = {"file": key, "base": path.name}
        for n, d in list(folders.items())[1:]:
            p = input_files(d).get(key)
            row[n] = ("(none)" if p is None else p.name if _file_hashes(d).get(key) == base_hashes[key]
                      else f"{p.name} (DIFFERENT)")
        rows.append(row)
    files = pd.DataFrame(rows, columns=["file", *folders])

    tables = {n: _along_channel(d) for n, d in folders.items()}
    stats = []
    for col in [c for c in SECTION_COLUMNS if c in tables["base"]]:
        for stat in ("min", "mean", "max"):
            stats.append({"parameter": col, "statistic": stat,
                          **{n: round(float(getattr(t[col], stat)()), 6) for n, t in tables.items()}})
    return {"parameters": parameters, "files": files,
            "section_parameters": pd.DataFrame(stats, columns=["parameter", "statistic", *folders])}


def write_overview(project, file_name=None):
    """Write :func:`cases_overview` to Excel; what differs from the base case is filled in orange.

    Returns:
        Path: The written file (``project.overview_file`` by default).
    """
    from ._xlsx import write_tables

    file_name = Path(file_name or project.overview_file)
    file_name.parent.mkdir(parents=True, exist_ok=True)
    tables = cases_overview(project)
    cases = [c for c in tables["parameters"].columns[2:]]
    highlight = {k: ("base", cases[0]) for k in tables} if cases else None
    return write_tables(file_name, tables, highlight=highlight, legend={
        "sheet parameters": "Every value of config.yaml: one row per key, one column for the base case and one per "
                            "case. In orange, what differs from the base case",
        "sheet files": "Input files named by config.yaml. '(DIFFERENT)': the content is not that of the base case "
                       "(replaced with files: or changed with along_channel:)",
        "sheet section_parameters": "Min, mean and max along the channel of the section parameters "
                                    "(along_channel_data): nmann (Manning n), kh (dispersion, m²/s), Sf (lateral "
                                    "storage factor), beta. Full profiles: section_parameters.png in each case folder",
        "base": f"Base case: {project.base_case}",
        "cases": f"Case folders: {project.cases_dir}",
    })

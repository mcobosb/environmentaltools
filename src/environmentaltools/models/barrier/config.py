"""Configuration of BARRIER cases (the model's own ``config.yaml``) and projects (``barrier.yaml``).

A *case* is a folder with the ``config.yaml`` read by BARRIER and the input files it
names (relative to that folder). A *project* is a YAML file with a base case, the list of
cases (the base case plus changes), where everything is written, the executable and the
postprocessing, so that the whole workflow runs from it (prepare → run → postprocess)::

    base_case: base           # case folder used as starting point
    executable: null          # BARRIER executable or list of candidates (null → BARRIER_EXE or PATH)
    executables:              # other builds, by name, for the cases that say `executable: <name>`
      centroid: [/path/on/mac/barrier, /path/on/wsl/barrier]
    cases:
      reference: {}
      rough:
        executable: centroid  # optional: another build (a name of `executables`, or a path)
        config: {hydrodynamics: {courant_number: 0.2}}
        along_channel: {nmann: {scale: 1.1}}
        files: {tides.csv: tides_2010.csv}
    extract:                  # series at these points (columns name, km to the mouth) and figures
      points: points.xlsx
    compare:                  # every case against this one
      reference: reference

See ``barrier_template.yaml`` in this folder for every option.
"""

import copy
from pathlib import Path

import yaml

from ..swan.config import deep_merge
from .inputs import EXACT

#: Defaults of a BARRIER project file.
DEFAULTS = {
    "executable": None,
    "executables": {},
    "base_case": "outputs/1_base/base_case",       # what the steps write: outputs/, one folder per step
    "geometry": None,
    "parameters": None,
    "simulation": None,
    "base_report_dir": "outputs/1_base/report",
    "cases_dir": "outputs/2_prepare",
    "results_dir": "outputs/3_run",
    "postprocess_dir": "outputs/4_postprocess",
    "overview_file": None,
    "timeout_hours": None,
    "work_dir": None,
    "cases_file": None,
    "variants": {},
    "extract": None,
    "compare": None,
    "legend_notes": {},
    "observations": None,
    "external": {},
}

#: Keys of a case in the project file.
CASE_KEYS = {"config", "along_channel", "files", "executable"}
#: Columns of the cases table, named <section of barrier.yaml>.<key>: {column: (what it changes, legend text)}. A
#: parameter column (parameters.nmann, .Sf, .kh, .beta) is a number (the same in every section), a csv file of km and
#: value next to the table, or a list [[km, value], ...] (linear in between); parameters.<parameter>_scale multiplies
#: the profile of the base case. Options of BARRIER itself (standard or of a build) are not here: they go as
#: config.<path in config.yaml>, as under simulation: config and parameters: config of barrier.yaml.
CASE_COLUMNS = {
    # simulation
    "simulation.end": (("config", "run", "end_date"),
            "End of the run (date, e.g. 2008-06-01); the boundary series of the base case must cover it"),
    "simulation.courant_number": (("config", "hydrodynamics", "courant_number"), "Courant number"),
    "simulation.timestep": (("config", "run", "timestep"), "Output interval (s)"),
    "simulation.salinity": (("config", "transport", "salinity", "boundary_conditions", "downstream", "value"),
                 "Sea salinity at the mouth (psu), constant: replaces the value or the series of the base case"),
    "simulation.river_salinity": (("config", "transport", "salinity", "boundary_conditions", "upstream", "value"),
                       "Salinity of the river water at the upstream boundary (psu), constant"),
    # parameters
    **{f"parameters.{p}": (("along_channel", p), f"{name}: a number (every section), a csv of km and value next to "
                                                 "this table, or [[km, value], ...] (linear in between, constant "
                                                 "beyond)")
       for p, name in (("nmann", "Manning n"), ("Sf", "Storage factor Sf"), ("kh", "Dispersion Kh (m2/s)"),
                       ("beta", "Momentum coefficient β"))},
    **{f"parameters.{p}_scale": (("along_channel", p, "scale"), f"{name} of the base case × this number")
       for p, name in (("nmann", "Manning n"), ("Sf", "Sf"), ("kh", "Kh"), ("beta", "β"))},
    "executable": (("executable",), "BARRIER build: a name of 'executables' in barrier.yaml (or a path); empty: the "
                                    "project executable"),
}


def read_cases_table(file_name, sheet_name=None):
    """Read the cases table (xlsx or csv): one row per case, one column per change of the base case.

    Columns:

    - ``case``: name of the case (also its folder name).
    - ``description`` (or ``notes``, ``comment``) and columns starting with ``_``: free text, ignored.
    - ``<section of barrier.yaml>.<key>`` (:data:`CASE_COLUMNS`): ``simulation.end``, ``.courant_number``,
      ``.timestep``, ``.salinity``, ``.river_salinity``; ``parameters.nmann``, ``.Sf``, ``.kh``, ``.beta`` (a number, a
      csv of km and value next to the table, or ``[[km, value], ...]``) and ``parameters.<parameter>_scale``;
      ``executable``.
    - ``config.<path in config.yaml>``: any option of BARRIER, as under ``simulation: config`` and
      ``parameters: config`` of ``barrier.yaml``, e.g. ``config.transport.salinity.kh_discharge_exponent``.

    Advanced, any other change:

    - ``along_channel.<column>.<option>``: section parameters (``nmann``, ``kh``, ``Sf``, ``beta``) with the
      options of :func:`~environmentaltools.models.barrier.set_section_parameter`, e.g.
      ``along_channel.nmann.scale`` = 1.1, ``along_channel.kh.points`` = ``[[0, 10], [50000, 300]]``;
      with ``along_channel.kh.coordinate`` = ``km`` the positions are km from the mouth, e.g.
      ``along_channel.kh.scale`` = ``[[0, 0.7], [20, 0.7], [22, 1], [104.85, 1]]``.
      ``along_channel.<column>.file`` reads the ``points`` from a csv (columns x, value) next to the table.
    - ``files.<name in the case>``: file that replaces that input (relative to the table), e.g.
      ``files.tides.csv`` = ``tides_2010.csv``.
    - ``executable``: BARRIER build of the case, a name of ``executables`` in the project file (or a path);
      empty → the project ``executable``.
    - Anything else is a key of BARRIER's ``config.yaml`` written with dots, e.g.
      ``hydrodynamics.courant_number`` or ``run.end_date`` (``config.`` in front is optional).

    An empty cell means "as in the base case".

    Args:
        file_name (str | Path): Excel (sheet ``cases``, else the first one) or csv file.
        sheet_name (str | None): Sheet to read.

    Returns:
        dict: ``{case: {"config": …, "along_channel": …, "files": …}}`` as in the project file.
    """
    import pandas as pd

    from ..common.tables import read_changes_table, set_nested

    def column(col, value, case, f):
        if col in CASE_COLUMNS:
            keys = list(CASE_COLUMNS[col][0])
            if keys[0] == "along_channel" and len(keys) == 2:            # a parameter: number, csv or points
                if isinstance(value, str):
                    if not (f.parent / value).exists():
                        raise FileNotFoundError(f"{f.name}, column '{col}': {f.parent / value} does not exist "
                                                "(paths are relative to the cases table)")
                    pts = pd.read_csv(f.parent / value, **EXACT)
                    value = pts.iloc[:, :2].to_numpy(dtype=float).tolist()
                if isinstance(value, list):
                    set_nested(case, keys + ["points"], value)
                    set_nested(case, keys + ["coordinate"], "km")
                else:
                    set_nested(case, keys + ["value"], value)
                return True
            if col == "simulation.end":
                value = pd.Timestamp(value).strftime("%Y-%m-%dT%H:%M:%S")
            if col == "executable":
                value = str(value)
            if col in ("simulation.salinity", "simulation.river_salinity"):      # constant: no series file
                set_nested(case, keys[:-1] + ["file"], "")
            set_nested(case, keys, value)
            return True
        if col.startswith("files."):
            set_nested(case, ["files", col[len("files."):]], str(value))
            return True
        if col == "executable":
            case["executable"] = str(value)
            return True
        keys = col.split(".")
        if keys[0] == "along_channel":
            if len(keys) != 3:
                raise ValueError(f"{f.name}: column '{col}' must be along_channel.<column>.<option>")
            if keys[2] == "file":
                pts = pd.read_csv(f.parent / str(value), **EXACT)
                keys, value = keys[:2] + ["points"], pts.iloc[:, :2].to_numpy(dtype=float).tolist()
            set_nested(case, keys, value)
            return True
        set_nested(case, ["config", *(keys[1:] if keys[0] == "config" else keys)], value)
        return True

    return read_changes_table(file_name, "case", sheet_name, "cases", column)

#: Keys of a case ``config.yaml`` that name input files (relative to the case folder).
FILE_KEYS = [
    ("geometry", "along_channel_file"),
    ("geometry", "cross_sections_file"),
    ("hydrodynamics", "boundary_conditions", "upstream", "file"),
    ("hydrodynamics", "boundary_conditions", "downstream", "file"),
    ("hydrodynamics", "forcing", "tributaries_file"),
    ("transport", "salinity", "initial_file"),
    ("transport", "salinity", "boundary_conditions", "downstream", "file"),
    ("transport", "temperature", "initial_file"),
    ("transport", "temperature", "boundary_conditions", "upstream", "file"),
    ("transport", "temperature", "boundary_conditions", "downstream", "file"),
    ("transport", "temperature", "heat_flux", "heat_flux_file"),
    ("transport", "sediment", "properties_file"),
]


def read_config(case_dir):
    """Read the ``config.yaml`` of a case folder as a dict."""
    return yaml.safe_load((Path(case_dir) / "config.yaml").read_text(encoding="utf-8")) or {}


def write_config(config, case_dir):
    """Write ``config`` as the ``config.yaml`` of a case folder (comments of the original are lost)."""
    f = Path(case_dir) / "config.yaml"
    f.write_text(yaml.safe_dump(config, sort_keys=False, allow_unicode=True), encoding="utf-8")
    return f


#: Largest Courant number of BARRIER for each TVD limiter (``hydrodynamics.tvd_limiter.method``; ``None``: without
#: TVD or without a method): a larger ``courant_number`` is lowered to it (``simulation.cpp`` of BARRIER).
COURANT_MAX = {"minmod": 0.6, "roe": 0.4, "vanleer": 0.6, "vanalbada": 0.6, None: 0.9}


def _get(d, keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def input_files(case_dir, config=None):
    """Input files named by the ``config.yaml`` of a case.

    Args:
        case_dir (str | Path): Case folder.
        config (dict | None): Configuration (read from the folder if not given).

    Returns:
        dict: ``{"geometry.along_channel_file": Path, …}`` for every non-empty file key.
    """
    config = config if config is not None else read_config(case_dir)
    out = {}
    for keys in FILE_KEYS:
        v = _get(config, keys)
        if v not in (None, ""):
            out[".".join(keys)] = Path(case_dir) / str(v)
    return out


def start_date(config):
    """Start of the simulation (``run: start_date``) as a Timestamp."""
    import pandas as pd

    return pd.Timestamp(config["run"]["start_date"])


def check_config(config):
    """Settings of a case ``config.yaml`` that give a wrong result although BARRIER ends without error.

    Without the TVD limiter (``hydrodynamics: tvd_limiter: enabled: true``, off by default) BARRIER leaves
    the interior of the channel as it starts: only the boundary sections change, and the run still ends
    "successfully" (seen with the builds of November 2026). A ``courant_number`` above the maximum of the
    limiter (``COURANT_MAX``) is lowered to that maximum; BARRIER says so on the screen only from the
    commit ``bf0ce7d`` on (before, only in its log file).

    The hydrodynamic boundary conditions must be ``discharge`` or ``elevation`` at each end
    (:data:`~environmentaltools.models.barrier.base_case.BOUNDARIES`), the only types that work. BARRIER takes a
    missing or unknown type as ``free``, which imposes nothing (with a tide at the other end the water enters or
    leaves without control), and said nothing before the commit ``e5166cb``; ``reflective`` is a discharge of 0
    and, before the commit ``6703828``, at the mouth it dried the mouth and emptied the estuary.

    Args:
        config (dict): Configuration (see :func:`read_config`).

    Returns:
        list[str]: One message per problem (empty if there is none).
    """
    problems = []
    tvd = _get(config, ("hydrodynamics", "tvd_limiter", "enabled"))
    if not tvd:
        problems.append("hydrodynamics.tvd_limiter.enabled is not true: BARRIER will only change the boundary "
                        "sections (the tide does not enter the channel)")
    courant = _get(config, ("hydrodynamics", "courant_number"))
    method = _get(config, ("hydrodynamics", "tvd_limiter", "method")) if tvd else None
    top = COURANT_MAX.get(method, COURANT_MAX[None])
    if isinstance(courant, (int, float)) and courant > top:
        problems.append(f"hydrodynamics.courant_number {courant:g} is above the maximum of the limiter "
                        f"({method or 'none'}: {top:g}): BARRIER runs with {top:g}")
    for end in ("upstream", "downstream"):
        kind = _get(config, ("hydrodynamics", "boundary_conditions", end, "type"))
        kind = {2: "elevation", 3: "discharge"}.get(kind, kind)
        if kind in ("discharge", "elevation"):
            continue
        key = f"hydrodynamics.boundary_conditions.{end}.type"
        use = "use discharge (0: closed) or elevation (a level)"
        if kind is None:
            problems.append(f"{key} is missing: BARRIER takes it as free, which imposes nothing; {use}")
        elif kind in ("free", 0):
            problems.append(f"{key} is free: it imposes nothing (with a tide, water enters or leaves without "
                            f"control); {use}")
        elif kind in ("reflective", 1):
            problems.append(f"{key} is reflective: use discharge with a series of 0 (a closed end; a reflective "
                            "mouth dries and empties the estuary in BARRIER before 6703828)")
        else:
            problems.append(f"{key} {kind} is not a type of BARRIER: it is taken as free; {use}")
    return problems


class BarrierProject:
    """BARRIER project configuration (``barrier.yaml``).

    Args:
        source (str | Path | dict): YAML file or dictionary.
        overrides (dict | None): Values that replace those of ``source``, merged key by key; its ``cases`` are
            added to those of ``source`` (a case with the same name is merged with it).

    Attributes:
        data (dict): Full configuration (defaults + file + overrides).
        base_dir (Path): Folder used to resolve relative paths.
    """

    def __init__(self, source, overrides=None):
        if isinstance(source, (str, Path)):
            self.file = Path(source).resolve()
            raw = yaml.safe_load(self.file.read_text(encoding="utf-8")) or {}
            self.base_dir = self.file.parent
        else:
            self.file, raw, self.base_dir = None, copy.deepcopy(dict(source)), Path.cwd()
        overrides = copy.deepcopy(dict(overrides or {}))
        for d in (raw, overrides):
            if "cases" in d:                     # 'cases' is the documented name, 'variants' the old one
                d["variants"] = d.pop("cases")
        self.data = deep_merge(deep_merge(DEFAULTS, raw), overrides)
        self.data["variants"] = {name: (v or {}) for name, v in (self.data["variants"] or {}).items()}
        f = self.cases_file
        if f is not None and f.exists():
            # files: of the table are relative to the table: make them relative to the project file, so that
            # the case (and its fingerprint) is the same on every computer (Mac, WSL…)
            import os

            for name, case in read_cases_table(f).items():
                if name in self.data["variants"]:
                    raise ValueError(f"Case '{name}' is both in the project file and in {f.name}")
                for k, v in (case.get("files") or {}).items():
                    case["files"][k] = Path(os.path.relpath(f.parent / v, self.base_dir)).as_posix()
                self.data["variants"][name] = case
        self.validate()

    def __getitem__(self, key):
        return self.data[key]

    def get(self, key, default=None):
        return self.data.get(key, default)

    def path(self, value):
        """Resolve a path relative to the YAML folder."""
        if value is None:
            return None
        p = Path(value).expanduser()
        return p if p.is_absolute() else (self.base_dir / p).resolve()

    @property
    def base_case(self):
        return self.path(self.data["base_case"])

    @property
    def cases_dir(self):
        return self.path(self.data["cases_dir"])

    @property
    def results_dir(self):
        return self.path(self.data["results_dir"])

    @property
    def cases_file(self):
        """Table of cases (xlsx/csv), if the project uses one (see :func:`read_cases_table`)."""
        return self.path(self.data["cases_file"]) if self.data["cases_file"] else None

    @property
    def postprocess_dir(self):
        return self.path(self.data["postprocess_dir"])

    @property
    def overview_file(self):
        """Excel file comparing the base case and the cases (default ``<cases_dir>/cases_overview.xlsx``)."""
        return self.path(self.data["overview_file"]) if self.data["overview_file"] else \
            self.cases_dir / "cases_overview.xlsx"

    @property
    def work_dir(self):
        """Local folder where BARRIER writes while running (``true`` → the system temporary folder)."""
        w = self.data["work_dir"]
        if w is True:
            import tempfile

            return Path(tempfile.gettempdir())
        return self.path(w) if w else None

    @property
    def executable(self):
        """Configured executable(s): one path or a list of candidates (the first that exists is used)."""
        exe = self.data["executable"]
        if isinstance(exe, (list, tuple)):
            return [self.path(e) for e in exe]
        return self.path(exe)

    def case_executable(self, case):
        """Executable of a case: its ``executable`` (a name of ``executables`` or a path), else the project one.

        Returns:
            tuple: ``(name, executable)``; ``name`` is ``None`` for the project executable, and ``executable`` is
            what :func:`~environmentaltools.models.barrier.barrier_executable` takes (a path or a list).
        """
        name = self.data["variants"][case].get("executable")
        if not name:
            return None, self.executable
        exe = self.data["executables"].get(name, name)
        if isinstance(exe, (list, tuple)):
            return name, [self.path(e) for e in exe]
        return name, self.path(exe)

    @property
    def case_names(self):
        return list(self.data["variants"])

    def validate(self):
        d = self.data
        if not d["base_case"]:
            raise ValueError("The project has no 'base_case'")
        if not d["variants"] and not d["cases_file"]:
            raise ValueError("The project has no 'cases' nor 'cases_file' (use 'reference: {}' for the base case alone)")
        for name, v in d["variants"].items():
            unknown = set(v) - CASE_KEYS
            if unknown:
                raise ValueError(f"Case '{name}': unknown keys {sorted(unknown)} (use config, along_channel, files, "
                                 "executable)")
        if d["geometry"]:
            from .geometry import GEOMETRY_TYPES

            if not isinstance(d["geometry"], dict) or d["geometry"].get("type") not in GEOMETRY_TYPES:
                raise ValueError(f"geometry: needs 'type', one of {sorted(GEOMETRY_TYPES)}")
        if d["parameters"]:
            from .parameters import PARAMETER_KEYS

            unknown = set(d["parameters"]) - PARAMETER_KEYS if isinstance(d["parameters"], dict) else {"?"}
            if unknown:
                raise ValueError(f"parameters: unknown keys {sorted(unknown)}; use {sorted(PARAMETER_KEYS)}")
            if d["parameters"].get("config") and not d["simulation"]:
                raise ValueError("parameters: 'config' is written into the config.yaml of the section 'simulation', "
                                 "which the project does not have")
        if d["simulation"]:
            from .base_case import SIMULATION_KEYS

            unknown = set(d["simulation"]) - SIMULATION_KEYS if isinstance(d["simulation"], dict) else {"?"}
            if unknown:
                raise ValueError(f"simulation: unknown keys {sorted(unknown)}; use {sorted(SIMULATION_KEYS)}")
        if d["observations"]:
            from .observations import OBSERVATION_KEYS

            obs = d["observations"]
            unknown = set(obs) - OBSERVATION_KEYS if isinstance(obs, dict) else {"?"}
            if unknown:
                raise ValueError(f"observations: unknown keys {sorted(unknown)}; use {sorted(OBSERVATION_KEYS)}")
            if not obs.get("file") or not obs.get("stations"):
                raise ValueError("observations: needs 'file' (the observed series) and 'stations' (the stations)")
            if not isinstance(obs.get("cases") or [], list):
                raise ValueError("observations: 'cases' is a list of cases (or of outputs of 'external')")
        if not isinstance(d["external"] or {}, dict):
            raise ValueError("external: {name: NetCDF file or results folder} of other BARRIER outputs")
        clash = set(d["external"] or {}) & set(d["variants"])
        if clash:
            raise ValueError(f"external: {sorted(clash)} are also cases of the list; give them another name")
        if "postprocess" in d:
            raise ValueError("postprocess: the section is now three (2026-11-29): 'extract' (points, points_columns, "
                             "variables, forcings, window_hours, along_channel), 'compare' (reference: a case or an "
                             "output of 'external', pairs, tolerances, stations_km, zoom_days, window_hours) and "
                             "'observations'; 'legend_notes' goes alone. See barrier_template.yaml")
        from .postprocess import COMPARE_KEYS, EXTRACT_FORMATS, EXTRACT_KEYS

        section = d["compare"]
        unknown = set(section) - COMPARE_KEYS if isinstance(section, dict) else ({"?"} if section else set())
        if unknown:
            raise ValueError(f"compare: unknown keys {sorted(unknown)}; use {sorted(COMPARE_KEYS)}")
        e = d["extract"]
        if e and not isinstance(e, dict):
            raise ValueError("extract: the options of one extraction, or {name: options} for several")
        if e:
            named = not (set(e) & EXTRACT_KEYS)        # one extraction: its options; several: {name: options}
            for name, opts in (e.items() if named else [(None, e)]):
                where = f"extract: {name}" if name else "extract"
                if not isinstance(opts, dict):
                    raise ValueError(f"{where}: the options of an extraction ({sorted(EXTRACT_KEYS)})")
                unknown = set(opts) - EXTRACT_KEYS
                if unknown:
                    hint = " (several extractions: each one under its name)" if not named else ""
                    raise ValueError(f"{where}: unknown keys {sorted(unknown)}; use {sorted(EXTRACT_KEYS)}{hint}")
                if opts.get("format", "xlsx") not in EXTRACT_FORMATS:
                    raise ValueError(f"{where}: format is one of {EXTRACT_FORMATS}")
        if d["compare"]:
            c = d["compare"]
            pairs = c.get("pairs") or []
            if not c.get("reference") and not pairs:
                raise ValueError("compare: needs 'reference' (every case against it) and/or 'pairs' ([[a, b], ...])")
            if not all(isinstance(pr, (list, tuple)) and len(pr) == 2 for pr in pairs):
                raise ValueError("compare: 'pairs' is a list of pairs [a, b] (a compared with b: a − b)")
            known = set(d["variants"]) | set(d["external"] or {})
            named = ({c["reference"]} if c.get("reference") else set()) | {n for pr in pairs for n in pr}
            if d["variants"] and named - known:          # no cases yet: prepare writes them
                raise ValueError(f"compare: {sorted(named - known)} are neither cases nor outputs of 'external'")
        return True


#: Project file template: the four blocks with every option, an idealised channel that runs as it comes.
TEMPLATE = Path(__file__).with_name("barrier_template.yaml")


def new_project(folder, overwrite=False, verbose=True):
    """Create a BARRIER project: ``folder/barrier.yaml`` (:data:`TEMPLATE`), ``folder/cases.xlsx`` and ``folder/inputs``.

    The project file has the four blocks of the workflow (the model, the cases, the runs, the analysis) with every
    option commented. The cases table has two example cases: ``base_case`` (the base case, which the others are
    compared with) and ``001_manning_x1.1``. As it comes the project models an idealised channel and runs with one
    ``all``; then block 1 is replaced with the real channel, with its files in the empty folder ``inputs``.

    Args:
        folder (str | Path): Project folder (created if needed).
        overwrite (bool): Replace an existing ``barrier.yaml``.

    Returns:
        Path: The project file.
    """
    folder = Path(folder)
    f = folder / "barrier.yaml"
    if f.exists() and not overwrite:
        raise FileExistsError(f"{f} exists (overwrite=True to replace it)")
    from .cases import write_cases_table

    (folder / "inputs").mkdir(parents=True, exist_ok=True)
    f.write_text(TEMPLATE.read_text(encoding="utf-8"), encoding="utf-8")
    if overwrite or not (folder / "cases.xlsx").exists():
        write_cases_table(folder / "cases.xlsx")
    if verbose:
        print(f"New BARRIER project in {folder}: barrier.yaml (edit it), cases.xlsx (two example cases) and inputs/ "
              f"(empty: put your DEM, axis, tide and discharge here).\n"
              f"Run it: python -m environmentaltools.models.barrier all {f}")
    return f


def load_project(source, overrides=None):
    """Load a BARRIER project (YAML file or dict) with optional overrides."""
    return BarrierProject(source, overrides)

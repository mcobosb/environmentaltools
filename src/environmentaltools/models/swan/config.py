"""Configuration of a SWAN project (YAML file + Python overrides).

A project is described by a YAML file (see ``swan_template.yaml`` in this
folder). Relative paths are resolved against the folder of the YAML file.
Every value can be overridden from Python with a nested dictionary.

Physics and numerics are dictionaries of *named SWAN commands* (written
verbatim, in order), so that a variant can replace or remove (``null``) one of
them, e.g.::

    variants:
      S0: {physics: {wcap: "WCAP KOMEN delta=1"}}
      D2: {boundary_spectrum: {spreading_value: 2.0}}

The variants can also be a table (``variants_file``, Excel or csv): one row per
variant (column ``variant``) and one column per changed key written with dots
(``physics.wcap``, ``boundary_spectrum.spreading_value``…); an empty cell keeps the
base value and ``off`` removes a command. The cases are every sea state of the
states table (``states: file``) × every active variant (``active_variants``, all by
default), in one folder per variant: ``<variant>/<state>``.
"""

import copy
from pathlib import Path

import yaml

from ..common.grids import Grid

#: Defaults: stationary SWAN 41.51 set-up validated against Delft3D-WAVE 4.07 in the
#: ZyS article (Bergillos et al., 2017 + Komen delta = 0).
DEFAULTS = {
    "project": "swan",
    "inspect_dir": "outputs/1_inspect",      # what the steps write: outputs/, one folder per step
    "cases_dir": "outputs/2_prepare",
    "results_dir": "outputs/3_run",
    "archive_dir": None,
    "run_dir": None,
    "executable": "auto",
    "search_dirs": ["C:/Program Files/Deltares", "C:/Program Files (x86)/Deltares", "C:/SWAN", "/usr/local/bin"],
    "threads": None,
    "timeout_hours": 3,
    "keep_run_dir": False,
    "grids": {},
    "spectral_grid": {"ndir": 36, "fmin": 0.05, "fmax": 1.0, "msc": 24},
    "set": {"level": 0.0, "nor": 90.0, "depmin": 0.05, "maxmes": 1000, "maxerr": 2,
            "grav": 9.81, "rho": 1025.0, "inrhog": 1, "convention": "NAUTICAL"},
    "boundary_spectrum": {"shape": "JONSWAP", "gamma": 3.3, "period": "PEAK",
                          "spreading": "POWER", "spreading_value": 4.0},
    "physics": {
        "gen3": "GEN3 KOMEN DRAG WU",
        "wcap": "WCAP KOMEN delta=0",
        "breaking": "BREAK CON 1.00 0.73",
        "friction": "FRIC JON 0.067",
        "limiter": "LIM 10 1",
        "setup": "SETUP",
    },
    "numerics": {
        "dir": "NUM DIR cdd=0.50 SIGIM css=0.50",
        "accur": "NUM ACCUR 0.02 0.02 0.02 97.0 50",
    },
    "outputs": {
        "points": None,
        "point_quantities": ["XP", "YP", "DEPTH", "HSIGN", "TPS", "DIR", "DSPR", "WIND"],
        "point_spectra": False,
        "maps": {},
        "figures": None,
    },
    "states": {
        "file": None,
        "sheet": None,
        "id": None,
        "time": None,             # column with the date of each state (its cases then form a time series)
        "columns": {"Hs": "Hs", "Tp": "Tp", "Dir": "DirM", "Vv": "Vv", "DirV": "DirV", "spreading": None,
                    "level": None},
        "min_wind": 0.01,
    },
    "variants": {},
    "variants_file": None,
    "active_variants": None,     # variants prepared and run (null → all); each one is a folder of cases
    "overview_file": None,
    "postprocess_dir": "outputs/4_postprocess",
    # block 4: one section per mode; a mode without a section (None) is not done
    "extract": {"enabled": True, "grids": None, "format": "xlsx",
                "maps": {"cases": [], "quantity": None}},     # map figures of these cases (all their saved maps)
    "compare": None,             # {reference: <variant>, pairs: [[a, b]], quantities: [...], maps: {...}}
    "observations": None,        # {file, stations, start, end, max_lag_minutes, model_series, variants}
}

#: Text of a cell of the variants table that removes a SWAN command (``null`` in the YAML).
REMOVE = {"off", "null", "none", "remove"}


def read_variants_table(file_name, sheet_name=None):
    """Read the variants table (xlsx or csv): one row per variant, one column per changed key.

    Columns: ``variant`` (name; its cases go in the folder ``<variant>/<state>``), ``description`` or columns
    starting with ``_`` (free text) and any key of the project file written with dots, e.g.
    ``physics.wcap`` = ``WCAP KOMEN delta=1``, ``boundary_spectrum.spreading_value`` = 2,
    ``numerics.accur``. An empty cell keeps the base value; ``off`` removes a command.

    Returns:
        dict: ``{variant: nested dict of changes}``, as ``variants:`` in the project file.
    """
    from ..common.tables import read_changes_table, set_nested

    def column(col, value, changes, f):
        if value is False or (isinstance(value, str) and value.strip().lower() in REMOVE):   # YAML reads off as False
            set_nested(changes, col.split("."), None)
            return True
        return False

    return read_changes_table(file_name, "variant", sheet_name, "variants", column)


def deep_merge(base, override):
    """Recursively merge ``override`` into a copy of ``base``.

    ``None`` disables a command of a command dict; an empty dict replaces the whole entry.
    """
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and v and isinstance(out.get(k), dict):     # {} replaces (e.g. variants: {})
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


class SwanConfig:
    """SWAN project configuration.

    Args:
        source (str | Path | dict): YAML file or dictionary.
        overrides (dict | None): Values that replace those of ``source``.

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
            self.file, raw, self.base_dir = None, dict(source), Path.cwd()
        from .postprocess import _legacy_postprocess

        raw = _legacy_postprocess(dict(raw), self.file and self.file.name)
        self.data = deep_merge(deep_merge(DEFAULTS, raw), overrides)
        self.data["variants"] = {k: (v or {}) for k, v in (self.data["variants"] or {}).items()}
        f = self.variants_file
        if f is not None and f.exists():
            for name, v in read_variants_table(f).items():
                if name in self.data["variants"]:
                    raise ValueError(f"Variant '{name}' is both in the project file and in {f.name}")
                self.data["variants"][name] = v
        self._grids = None
        self.validate()

    # -------------------------------------------------------------- access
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
    def variant_names(self):
        """Variants that are prepared and run: ``active_variants`` (all of them when it is null)."""
        active = self.data.get("active_variants")
        return list(self.data["variants"]) if active is None else [str(v) for v in active]

    @property
    def variants_file(self):
        """Table of variants (xlsx/csv), if the project uses one (see :func:`read_variants_table`)."""
        return self.path(self.data["variants_file"])

    @property
    def overview_file(self):
        """Excel file to review the cases before running (default ``<cases_dir>/cases_overview.xlsx``)."""
        return self.path(self.data["overview_file"]) if self.data["overview_file"] else \
            self.cases_dir / "cases_overview.xlsx"

    @property
    def postprocess_dir(self):
        return self.path(self.data["postprocess_dir"])

    @property
    def cases_dir(self):
        return self.path(self.data["cases_dir"])

    @property
    def results_dir(self):
        return self.path(self.data["results_dir"])

    @property
    def run_dir(self):
        """Local folder where SWAN runs: ``run_dir`` of the project file; ``temp`` (or ``true``) → a folder of the
        system temporary folder, the same for this project every time (named after ``project`` and a fingerprint of
        ``results_dir``), e.g. when the results are in a synced folder; null → ``results_dir/_run``."""
        r = self.data["run_dir"]
        if r is True or (isinstance(r, str) and r.strip().lower() == "temp"):
            import hashlib
            import tempfile

            tag = hashlib.sha1(str(self.results_dir).encode()).hexdigest()[:8]
            return Path(tempfile.gettempdir()) / f"swan_{self.data['project']}_{tag}"
        return self.path(r) if r else self.results_dir / "_run"

    @property
    def archive_dir(self):
        """Folder for heavy outputs kept only on the computing machine (maps with ``store: archive``)."""
        return self.path(self.data["archive_dir"])

    def map_store(self, grid):
        """Where the map of ``grid`` is kept: ``"results"`` (default) or ``"archive"``."""
        return ((self.data["outputs"].get("maps") or {}).get(grid) or {}).get("store", "results")

    @property
    def grid_names(self):
        """Grid names in computation order (parents before nested grids)."""
        names, pending = [], list(self.data["grids"])
        while pending:
            for g in list(pending):
                parent = self.data["grids"][g].get("nested_in")
                if parent is None or parent in names:
                    names.append(g)
                    pending.remove(g)
                    break
            else:
                raise ValueError(f"Nesting cycle or unknown parent among grids {pending}")
        return names

    def children(self, grid_name):
        """Grids nested directly in ``grid_name``."""
        return [g for g in self.grid_names if self.data["grids"][g].get("nested_in") == grid_name]

    def grids(self):
        """Load the grids (cached) as :class:`Grid` objects."""
        if self._grids is None:
            self._grids = {name: self.load_grid(name) for name in self.grid_names}
        return self._grids

    def load_grid(self, name):
        """Grid ``name``: Delft3D ``grd`` (+ ``dep``) or ``regular``; ``bathymetry`` (xyz file)
        interpolates the depth onto the nodes when there is no ``dep``."""
        g = self.data["grids"][name]
        if "grd" in g:
            grid = Grid.from_delft(self.path(g["grd"]), self.path(g.get("dep")), name)
        else:
            r = g["regular"]
            grid = Grid.regular_grid(r["xp"], r["yp"], r.get("alp", 0.0), r["dx"], r["dy"], r["nx"], r["ny"],
                                     name, g.get("spherical", False))
        if "bathymetry" in g and grid.depth is None:
            import pandas as pd

            b = g["bathymetry"]
            xyz = pd.read_csv(self.path(b["file"]), sep=b.get("sep", r"[\s,;]+"), engine="python",
                              header=b.get("header", None), comment=b.get("comment", "#"))
            cols = b.get("columns", [0, 1, 2])
            pick = (lambda c: xyz[c]) if isinstance(cols[0], str) else (lambda c: xyz.iloc[:, c])
            grid.set_depth_from_points(pick(cols[0]), pick(cols[1]), pick(cols[2]),
                                       b.get("method", "linear"), b.get("positive_down", True))
        if grid.depth is None:
            raise ValueError(f"Grid '{name}' has no depth: give 'dep' or 'bathymetry'")
        return grid

    def variant(self, name):
        """Configuration of a variant (``None`` → the base configuration)."""
        if not name:
            return self
        new = SwanConfig.__new__(SwanConfig)
        new.file, new.base_dir, new._grids = self.file, self.base_dir, self._grids
        new.data = deep_merge(self.data, self.data["variants"][name])
        return new

    # ---------------------------------------------------------- validation
    def validate(self):
        d = self.data
        if not d["grids"]:
            raise ValueError("The configuration has no grids")
        for name, g in d["grids"].items():
            if "grd" not in g and "regular" not in g:
                raise ValueError(f"Grid '{name}': give 'grd' (+ 'dep') or 'regular'")
            if g.get("nested_in") and g["nested_in"] not in d["grids"]:
                raise ValueError(f"Grid '{name}': unknown parent '{g['nested_in']}'")
            if not g.get("nested_in") and not g.get("boundaries"):
                raise ValueError(f"Grid '{name}' is not nested and has no 'boundaries'")
        self.grid_names  # checks cycles
        for g, m in (d["outputs"].get("maps") or {}).items():
            if g not in d["grids"]:
                raise ValueError(f"Map for unknown grid '{g}'")
            if m.get("store", "results") not in ("results", "archive"):
                raise ValueError(f"Map '{g}': store must be 'results' or 'archive'")
            if m.get("store") == "archive" and not d.get("archive_dir"):
                raise ValueError(f"Map '{g}' has store: archive but there is no 'archive_dir'")
        unknown = set(d.get("active_variants") or []) - set(map(str, d["variants"]))
        if unknown:
            raise ValueError(f"active_variants: unknown variants {sorted(unknown)} (known: {list(d['variants'])})")
        for v in d["variants"]:
            if "grids" in d["variants"][v]:
                raise ValueError(f"Variant '{v}': changing grids is not supported; use another project")
        c = d.get("compare") or {}
        named = ([c["reference"]] if c.get("reference") is not None else []) + \
            [v for pair in (c.get("pairs") or []) for v in pair]
        unknown = set(map(str, named)) - set(map(str, d["variants"]))
        if unknown:
            raise ValueError(f"compare: unknown variants {sorted(unknown)} (known: {list(d['variants'])})")
        o = d.get("observations") or {}
        unknown = set(map(str, o.get("variants") or [])) - set(map(str, d["variants"]))
        if unknown:
            raise ValueError(f"observations: unknown variants {sorted(unknown)} (known: {list(d['variants'])})")
        return True


def check_config(cfg):
    """Settings of a SWAN configuration (the base or a variant) that do not do what they seem.

    SWAN applies some processes by default: a command removed from ``physics`` (``off`` in the variants table,
    ``null`` in the project file) leaves SWAN's default, not the process switched off. Checked with SWAN 41.51
    (annex G of the SWAN guide): without ``BREAK``, SWAN breaks the waves with α = 1.0 and γ = 0.73 (the same as
    the module's ``BREAK CON 1.00 0.73``); only ``OFF BREAKING`` switches it off.

    Args:
        cfg (SwanConfig): Configuration (e.g. ``cfg.variant(name)``).

    Returns:
        list[str]: One message per problem (empty when there is none).
    """
    commands = [" ".join(str(c).upper().split()) for c in (cfg["physics"] or {}).values() if c]
    problems = []
    if not any(c.startswith(("BRE", "OFF BRE")) for c in commands):
        problems.append("physics.breaking is removed, but SWAN still breaks the waves with its default (BREAK CON "
                        "1.0 0.73); to switch breaking off, add a command OFF BREAKING")
    return problems


#: Project template: the four blocks of the workflow, with every option commented (an idealised beach as it comes).
TEMPLATE = Path(__file__).with_name("swan_template.yaml")

#: Inputs of the template project written by :func:`new_project`: sea states and output points (a cross-shore
#: profile at 20, 10, 5 and 2 m depth over the bathymetry of :func:`~environmentaltools.models.swan.planar_beach`).
NEW_STATES = {"id": ["calm", "moderate", "storm"], "Hs": [1.0, 2.5, 4.0], "Tp": [7.0, 10.0, 12.0],
              "DirM": [180.0, 200.0, 165.0], "Vv": [0.0, 10.0, 15.0], "DirV": [180.0, 200.0, 170.0]}
NEW_POINTS = {"name": ["P20", "P10", "P05", "P02"], "x": [15000.0] * 4, "y": [4000.0, 6000.0, 7000.0, 7600.0]}


def new_project(folder, overwrite=False, verbose=True):
    """Create a SWAN project: ``folder/swan.yaml`` (:data:`TEMPLATE`) and its inputs in ``folder/inputs``.

    The project file has the four blocks of the workflow (the model, the cases, the runs, the analysis) with every
    option commented. As it comes it models an idealised straight beach and runs (``all``): ``inputs`` gets the
    bathymetry (:func:`~environmentaltools.models.swan.planar_beach`), three sea states (``states.csv``) and four
    output points along a cross-shore profile (``points.csv``). Then block 1 is replaced with the real coast and
    the tables with the real states and points. Input files that already exist are kept.

    Args:
        folder (str | Path): Project folder (created if needed).
        overwrite (bool): Replace an existing ``swan.yaml``.

    Returns:
        Path: The project file.
    """
    import pandas as pd

    from .inputs import planar_beach

    folder = Path(folder)
    f = folder / "swan.yaml"
    if f.exists() and not overwrite:
        raise FileExistsError(f"{f} exists (overwrite=True to replace it)")
    inputs = folder / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    f.write_text(TEMPLATE.read_text(encoding="utf-8"), encoding="utf-8")
    if not (inputs / "bathymetry.xyz").exists():
        planar_beach(file_name=inputs / "bathymetry.xyz")
    for name, table in (("states.csv", NEW_STATES), ("points.csv", NEW_POINTS)):
        if not (inputs / name).exists():
            pd.DataFrame(table).to_csv(inputs / name, index=False)
    if verbose:
        print(f"New SWAN project in {folder}: swan.yaml (edit it) and inputs/ (bathymetry, sea states, points).\n"
              f"Run it: python -m environmentaltools.models.swan all {f}")
    return f


def load_config(source, overrides=None):
    """Load a SWAN project configuration (YAML file or dict) with optional overrides."""
    return SwanConfig(source, overrides)

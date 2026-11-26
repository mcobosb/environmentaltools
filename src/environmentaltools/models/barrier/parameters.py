"""Calibration parameters of a BARRIER model, kept apart from its geometry.

BARRIER reads the geometry and the parameters of each section from one file, ``along_channel_data.csv``, by
position (``x, z, nmann, xutm, yutm, AngMd, AngMi, beta, Sf, kh``). In a project they are kept apart: the section
``geometry`` gives the shape and the position of the channel (``cross-sections.csv`` and
:data:`~environmentaltools.models.barrier.geometry.GEOMETRY_COLUMNS`) and the section ``parameters`` the values
calibrated on it, each one with its own entry::

    parameters:
      nmann: {file: inputs/nmann.csv}            # a long profile: csv of km to the mouth and value
      Sf: 1                                      # a constant
      kh: {points: [[0, 70.1], [17.15, 70.1], [19.15, 250]]}   # a short profile, in sight (km to the mouth)
      beta: 1
      config:                                    # calibrated options of BARRIER's config.yaml
        transport: {salinity: {kh_discharge_exponent: 0.8}}

:func:`prepare_parameters` puts both together in the ``along_channel_data.csv`` of the base case, with the columns
in BARRIER's order; ``config`` is merged into the ``config.yaml`` that the section ``simulation`` writes. Positions
are km to the mouth unless an entry says ``coordinate: x``, so the same parameters fit any set of sections of the
channel. The base case is then the calibrated model, and the cases are changes of it.
"""

from pathlib import Path

import pandas as pd

from .inputs import read_csv, set_section_parameter, write_csv

#: Columns of ``along_channel_data.csv`` that are parameters (the rest are the geometry).
PARAMETER_COLUMNS = ["nmann", "beta", "Sf", "kh"]
#: Values of the parameters not given (``kh`` is left out: BARRIER then uses ``transport.salinity.dispersion_kh``).
PARAMETER_DEFAULTS = {"nmann": 0.03, "beta": 1.0, "Sf": 1.0}
#: Keys of the ``parameters`` section of a project file.
PARAMETER_KEYS = set(PARAMETER_COLUMNS) | {"config"}
#: Options of a parameter given as a profile (those of :func:`set_section_parameter`, plus ``file``). ``scale`` and
#: ``add`` are left to the cases: they change a profile that exists, and a parameter of the base case is absolute.
SPEC_KEYS = {"value", "points", "steps", "file", "sigma", "coordinate"}


def read_profile(file_name):
    """Profile of a parameter from a csv: first column the position, second the value.

    The header line is optional; BARRIER files (header starting with ``;``) are read too. Numbers are read exactly
    (see :func:`~environmentaltools.models.barrier.read_csv`), so a profile taken from a calibrated model gives back
    the same values at its sections.

    Returns:
        list[list[float]]: ``[[position, value], ...]``, for ``points`` of :func:`set_section_parameter`.
    """
    f = Path(file_name)
    with open(f) as fh:
        first = fh.readline().strip()
    if first.startswith(";"):
        df = read_csv(f)
    else:
        sep = ";" if ";" in first else "," if "," in first else r"\s+"
        field = pd.Series(first.split(sep if sep != r"\s+" else None)[:1])
        header = None if pd.to_numeric(field, errors="coerce").notna().all() else 0
        df = pd.read_csv(f, sep=sep, header=header, float_precision="round_trip")
    if df.shape[1] < 2:
        raise ValueError(f"{f.name}: needs two columns (position, value)")
    return df.iloc[:, :2].apply(pd.to_numeric).to_numpy(dtype=float).tolist()


def apply_parameters(sections, parameters):
    """``along_channel_data`` of a model: the geometry of its sections with the parameters.

    Args:
        sections (pd.DataFrame): One row per section with
            :data:`~environmentaltools.models.barrier.geometry.GEOMETRY_COLUMNS`; parameter columns it already has
            are kept unless ``parameters`` gives them.
        parameters (dict): ``{column: entry}`` for ``nmann``, ``beta``, ``Sf`` and ``kh``. An entry is a number
            (the same in every section) or a dict with the options of :func:`set_section_parameter` (``value``,
            ``points``, ``steps``, ``sigma``, ``coordinate``) or ``file`` (a csv read with :func:`read_profile`,
            taken as ``points``). Positions are km to the mouth unless ``coordinate: x``.

    Returns:
        pd.DataFrame: The table, columns in BARRIER's order (``kh`` only if given or already there). Parameters
        given nowhere take :data:`PARAMETER_DEFAULTS`.
    """
    from .geometry import ALONG_COLUMNS, GEOMETRY_COLUMNS

    missing = [c for c in GEOMETRY_COLUMNS if c not in sections]
    if missing:
        raise ValueError(f"sections: missing columns {missing}")
    out = sections.reset_index(drop=True).copy()
    for col, default in PARAMETER_DEFAULTS.items():
        if col not in out:
            out[col] = default
    for col, entry in parameters.items():
        if col not in PARAMETER_COLUMNS:
            raise ValueError(f"parameters: unknown parameter '{col}' (use {PARAMETER_COLUMNS})")
        if entry is None:
            continue
        if isinstance(entry, dict):
            kwargs = {"coordinate": "km", **entry}
            if "file" in kwargs:
                kwargs["points"] = read_profile(kwargs.pop("file"))
            out = set_section_parameter(out, col, **kwargs)
        else:
            out = set_section_parameter(out, col, value=float(entry))
    return out[[c for c in ALONG_COLUMNS if c in out]]


def parameter_settings(project):
    """The entries of the ``parameters`` section of a project file, with their files resolved.

    Returns:
        tuple[dict, dict]: ``{column: entry}`` (without ``config``) and ``{column: Path}`` of the entries given as a
        file.

    Raises:
        ValueError: If a key or an option is unknown.
    """
    cfg = dict(project["parameters"] or {})
    unknown = set(cfg) - PARAMETER_KEYS
    if unknown:
        raise ValueError(f"parameters: unknown keys {sorted(unknown)}; use {sorted(PARAMETER_KEYS)}")
    entries, files = {}, {}
    for col in PARAMETER_COLUMNS:
        entry = cfg.get(col)
        if entry is None:
            continue
        if isinstance(entry, dict):
            unknown = set(entry) - SPEC_KEYS
            if unknown:
                raise ValueError(f"parameters.{col}: unknown options {sorted(unknown)}; use {sorted(SPEC_KEYS)} "
                                 "(scale and add are for the cases)")
            entry = dict(entry)
            if "file" in entry:
                entry["file"] = files[col] = project.path(entry["file"])
        elif isinstance(entry, bool) or not isinstance(entry, (int, float)):
            raise ValueError(f"parameters.{col}: a number or a dict of options, not {entry!r}")
        entries[col] = entry
    return entries, files


def prepare_parameters(project, force=False, verbose=True):
    """Write ``along_channel_data.csv`` of the base case from the geometry and the ``parameters`` section, if pending.

    The geometry of the sections comes from ``base_report_dir/sections.csv`` (written by
    :func:`~environmentaltools.models.barrier.prepare_geometry`) or, without a ``geometry`` section, from the
    ``along_channel_data.csv`` the base case already has (its parameters are then replaced by those given). See
    :func:`apply_parameters` for the entries; ``config`` is written by
    :func:`~environmentaltools.models.barrier.prepare_simulation`.

    The file is written again when the section, the sections of the geometry or a file of an entry (size and date)
    change, or when it is missing or was edited by hand (a copy is kept in ``base_report_dir/edited``).
    ``base_report_dir`` gets ``parameters.png`` (the parameters along the channel) and ``parameters_signature.json``.

    Returns:
        bool: True if the file was written.
    """
    if not (project["geometry"] or project["parameters"]):
        return False
    import matplotlib.pyplot as plt

    from .geometry import _geometry_files, pending, save_signature, sections_file
    from .plot import plot_section_parameters

    entries, inputs = parameter_settings(project)
    base, report = project.base_case, project.path(project["base_report_dir"])
    along_name = _geometry_files(base)["along_channel_file"]
    if project["geometry"]:
        source = inputs["geometry sections"] = sections_file(project)
    else:
        source = base / along_name
        if not source.exists():
            raise FileNotFoundError(f"{source} is missing: without a 'geometry' section the base case must have it")
    settings = {k: v for k, v in (project["parameters"] or {}).items() if k != "config"}
    signature = report / "parameters_signature.json"
    why = "forced" if force else pending(signature, settings, inputs, base, [along_name], report)
    if why is None:
        if verbose:
            print(f"Parameters: up to date ({base})")
        return False
    if verbose:
        print(f"Parameters: {why} → writing {along_name}")

    table = read_csv(source)
    no_manning = "nmann" not in entries and "nmann" not in table
    along = apply_parameters(table, entries)
    base.mkdir(parents=True, exist_ok=True)
    report.mkdir(parents=True, exist_ok=True)
    write_csv(along, base / along_name)
    plot_section_parameters(along, file_name=report / "parameters.png")
    plt.close("all")
    save_signature(signature, settings, inputs, base, [along_name])
    if no_manning:
        print(f"Warning: no nmann in 'parameters': {PARAMETER_DEFAULTS['nmann']:g} in every section")
    return True

"""SWAN projects driven by a YAML file.

When to use: spectral wave propagation over real bathymetry in 2-D
(refraction, diffraction, nesting from deep water to the coast) for batches
of sea states. It gives wave fields and spectra, not currents or sediment
transport (see :mod:`environmentaltools.models.swan_copla`).

Workflow, from one project file (start from ``swan_template.yaml`` in this folder), in four blocks:

1. **the model**: grids and boundaries, physics, numerics and outputs, the same in every case
   (:func:`inspect_grids` helps to write the boundaries);
2. **the cases**: the sea states table (one row per state, ``states: file``) and, optionally, the
   variants table (``variants_file``: one row per variant, one column per changed key, e.g.
   ``physics.wcap``); the cases are states × variants (step ``prepare``);
3. **the runs**: SWAN in the cases without result (step ``run``);
4. **the analysis**: one section per mode, ``extract`` (tables of all the cases and maps of chosen ones) and
   ``compare`` (variants against a reference) (step ``postprocess``)::

    from environmentaltools.models import swan

    cfg = swan.load_config("swan.yaml")
    swan.prepare(cfg)          # 2. grids, nesting points, one folder per case + overview to review them
    swan.run(cfg)              # 3. on the machine with SWAN (resumable)
    swan.postprocess(cfg)      # 4. convergence.xlsx, extract/ (points.xlsx, maps), compare/

or from the terminal: ``python -m environmentaltools.models.swan all swan.yaml``.

Each step only does what is pending: a case whose state or variant changed (or every case,
if the grids changed) is written again and its result becomes pending; the rest are kept.
The results can also be read directly (``read_points``, ``summary``, ``read_map``…).

See ``swan_template.yaml`` in this folder for every option.
"""

from .config import (DEFAULTS, TEMPLATE, SwanConfig, check_config, deep_merge, load_config, new_project,
                     read_variants_table)
from .inputs import build_input, planar_beach, write_grid_files, write_nest_points
from .cases import boundary_distances, case_names, load_states, prepare, write_overview
from .run import run, swan_executable
from .read import (quantity_columns, read_map, read_points, read_print, read_spectra, read_spectra_case,
                   spectrum_parameters,
                   read_table, summary)
from .plot import (inspect_grids, plot_case_maps, plot_compare, plot_compare_maps, plot_grids, plot_map, plot_states,
                   plot_wave_field)
from .postprocess import compare_pairs, compare_variants, map_cases, postprocess
from .observations import compare_observations, model_series, read_observations

__all__ = [
    "DEFAULTS", "SwanConfig", "check_config", "deep_merge", "load_config", "new_project", "read_variants_table",
    "TEMPLATE",
    "build_input", "planar_beach", "write_grid_files", "write_nest_points",
    "boundary_distances", "case_names", "load_states", "prepare", "write_overview", "postprocess", "map_cases",
    "compare_pairs", "compare_variants", "compare_observations", "model_series", "read_observations",
    "run", "swan_executable",
    "quantity_columns", "read_map", "read_points", "read_print", "read_spectra", "read_spectra_case", "spectrum_parameters",
    "read_table", "summary",
    "inspect_grids", "plot_case_maps", "plot_compare", "plot_compare_maps", "plot_grids", "plot_map", "plot_states",
    "plot_wave_field",
]

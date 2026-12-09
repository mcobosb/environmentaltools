"""SWAN workflow in four blocks: the model → the cases → the runs → the analysis.

Start a project with ``python -m environmentaltools.models.swan new <folder>``: it writes
``<folder>/swan.yaml`` (every option explained, an idealised beach that runs as it comes) and
``<folder>/inputs/`` (bathymetry, sea states, output points). The project file is the only file to edit:

1. **The model**, the same in every case: the grids (regular, or curvilinear from Delft3D/RGFGRID
   ``.grd``/``.dep``), the boundaries of the outer grid, physics, numerics and outputs (points, spectra,
   maps). A nested grid is forced by its parent on its whole perimeter.
2. **The cases**: the sea states table (``states: file``, one row per state, e.g. the cases selected with
   MDA) × the variants table (``variants_file``, optional: one row per variant, one column per changed key
   written with dots, e.g. ``physics.wcap``; an empty cell keeps the base value and ``off`` removes a
   command). One folder per case: ``<variant>/<state>`` (without variants, just ``<state>``).
3. **The runs**: the SWAN executable, in the project file or in the environment variable ``SWAN_EXE``;
   threads; where the cases run (``run_dir``, local disk) and where the results go (``results_dir``).
4. **The analysis**: ``postprocess`` writes ``convergence.xlsx`` and one folder per mode with a section:
   ``extract/`` (``points.xlsx`` and the maps of the cases in ``extract: maps: cases``) and ``compare/``
   (every variant against ``compare: reference``).

Then run the steps, from Python (below) or from the terminal::

    python -m environmentaltools.models.swan prepare swan.yaml
    python -m environmentaltools.models.swan run swan.yaml                    # where SWAN is installed
    python -m environmentaltools.models.swan run swan.yaml --variant komen1   # only the cases of a variant
    python -m environmentaltools.models.swan postprocess swan.yaml
    python -m environmentaltools.models.swan all swan.yaml                    # the three in a row

Every step only does what is pending, so they can be run again at any time: change a row of a table (or
the grids) and ``prepare`` writes those cases again, ``run`` runs them and ``postprocess`` updates the
tables; switching a variant on or off leaves the cases of the others as they are.

As it comes, this script creates the idealised beach of ``new`` with a second variant and runs it (six
cases, about a minute with ``SWAN_EXE`` set). For a real coast, replace block 1 of ``swan.yaml`` and the
tables of ``inputs/``. Guide: "SWAN: user guide" in the documentation of environmentaltools.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import pandas as pd  # noqa: E402

from environmentaltools.models import swan  # noqa: E402

FOLDER = Path("ideal_beach")
PROJECT = FOLDER / "swan.yaml"
if not PROJECT.exists():
    swan.new_project(FOLDER)                   # swan.yaml + inputs/ (bathymetry, states, points)

# 1. THE MODEL (block 1 of swan.yaml). Before writing the boundaries of a real coast (with only the grids in
#    swan.yaml): draw the grids and list the stretches of water along their sides. The open sea is usually the
#    longest, deepest stretch: copy its segment_ij to   boundaries: - segment_ij: [i1, j1, i2, j2]
stretches = swan.inspect_grids(PROJECT, points=FOLDER / "inputs" / "points.csv", file_name=FOLDER / "00_grids.png",
                               table_file=FOLDER / "00_boundary_stretches.xlsx")
print(stretches[["grid", "side", "segment_ij", "depth_mean", "length_km"]])

# 2. THE CASES: the sea states of inputs/states.csv × the variants of a table: here the base set-up and the
#    whitecapping of Delft3D-WAVE 4.07 (delta = 1). In a real project, variants_file goes in swan.yaml
variants = FOLDER / "inputs" / "variants.csv"
if not variants.exists():
    pd.DataFrame({"variant": ["base", "komen1"], "description": ["validated set-up", "as Delft3D-WAVE 4.07"],
                  "physics.wcap": [None, "WCAP KOMEN delta=1"]}).to_csv(variants, index=False)
cfg = swan.load_config(PROJECT, {"variants_file": "inputs/variants.csv", "threads": 2,
                                 "compare": {"reference": "base"}})     # block 4: komen1 against base
swan.plot_grids(cfg).figure.savefig(FOLDER / "00_grids_and_boundaries.png", dpi=150)   # check the boundaries

# one folder per case, <variant>/<state>/ (INPUT_<k>_<grid> + case.json; grid files in _common/), and
# cases_overview.xlsx: every case with its status and the variants side by side → review it before running
manifest = swan.prepare(cfg)
print(manifest["status"].value_counts())

# 3. THE RUNS (computer with SWAN): the cases without result of the active variants; each one runs on local
#    disk (run_dir) and its outputs are copied to results_dir/<variant>/<state>/ with done.json. Interrupted?
#    Run it again: it goes on where it stopped
swan.run(cfg)                                  # or swan.run(cfg, variants=["komen1"]), cases=["base/storm"]

# 4. THE ANALYSIS: postprocess_dir/convergence.xlsx; extract/points.xlsx (every case × grid × point, with its
#    variant and sea state) and extract/maps/<variant>/<state>.png of the cases in extract: maps: cases (storm in
#    the template: the storm of every variant); compare/komen1_vs_base.xlsx and .png (komen1 against base, state
#    by state and point by point)
swan.postprocess(cfg)

# the results can also be read directly, e.g. Hs at every point of the nested grid, one column per variant
pts = swan.read_points(cfg, grids=["inner"])
print(pts.pivot_table(index=["state", "point"], columns="variant", values="hs").round(2))

"""Minimal SWAN project: the idealised beach that ``python -m environmentaltools.models.swan new`` creates.

A straight beach with a constant slope (40 m deep at the offshore boundary, coast 8 km away), an outer grid
forced along its offshore side and a finer grid nested in it, three sea states (calm, moderate, storm) and four
output points along a cross-shore profile (20, 10, 5 and 2 m deep). Runs prepare -> run -> postprocess in about
half a minute. The SWAN executable is taken from the environment variable SWAN_EXE::

    export SWAN_EXE=/path/to/swan4151/swan.exe
    python minimal_example.py
"""
import matplotlib

matplotlib.use("Agg")
from environmentaltools.models import swan  # noqa: E402

swan.new_project("ideal_beach")                                   # ideal_beach/swan.yaml + inputs/
cfg = swan.load_config("ideal_beach/swan.yaml", {"threads": 2})   # OpenMP threads of SWAN
swan.prepare(cfg)
swan.run(cfg)
swan.postprocess(cfg)                    # outputs/4_postprocess: convergence.xlsx, extract/points.xlsx, extract/maps/storm.png

points = swan.read_points(cfg, grids=["inner"])
print(points.pivot_table(index="case", columns="point", values="hs").round(2))
print(points.pivot_table(index="case", columns="point", values="dir").round(0))
print(swan.summary(cfg)[["case", "grid", "iterations", "accuracy", "converged", "errors"]])

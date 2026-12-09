"""BARRIER 1-D estuarine model: case set-up, execution, results and figures.

BARRIER (https://github.com/mcobosb/Barrier, M. Cobos) solves the cross-section
averaged Saint-Venant equations with salinity (and temperature and sediment)
transport along a channel described by cross-section tables. Section ``x = 0``
is the upstream boundary and the last section is the mouth.

When to use: tidal propagation and salt intrusion along an estuary or a tidal
river, over weeks to years, where the cross-section average is enough. It does
not resolve lateral or vertical structure (stratification, secondary currents).

Geometry: ``cross-sections.csv`` and ``along_channel_data.csv`` from a DEM (raster or xyz points) and a channel
axis with :func:`build_geometry`, for an idealised channel with :func:`prismatic_geometry`, or from a geometry built
elsewhere with :func:`geometry_from_files`; from the project file (section ``geometry``) with
:func:`prepare_geometry`.
Calibration parameters (Manning n, Kh, Sf, β and calibrated options of ``config.yaml``), kept apart from the
geometry: :func:`apply_parameters`; from the project file (section ``parameters``) with :func:`prepare_parameters`.
Starter base case (commented ``config.yaml`` with safe settings and the boundary series): :func:`new_base_case`; from
the project file (section ``simulation``) with :func:`prepare_simulation`. The three sections are the step
``base`` (:func:`prepare_base`).

Workflow, from one project file (start from ``barrier_template.yaml`` in this folder):
a base case (a folder with BARRIER's ``config.yaml`` and its CSV files) and a table of
cases (``cases_file``, Excel: one row per case, one column per change of the base case)::

    from environmentaltools.models import barrier

    project = barrier.load_project("barrier.yaml")
    barrier.prepare(project)       # create/update the cases + overview to review them
    barrier.run(project)           # run the cases without result (resumable)
    barrier.postprocess(project)   # the analysis: extract (series at points), compare (pairs of runs),
                                   # observations (the cases against them)

or, without writing code::

    python -m environmentaltools.models.barrier all barrier.yaml

Each step does only what is pending: a case changed in the list (or a changed base
case) is created and run again, and only new results are postprocessed.

The pieces can also be used one by one (``create_case``, ``run_case``,
``read_output``, ``extract_points``, ``compare`` and the ``plot_*`` functions).
"""

from .config import (TEMPLATE, BarrierProject, check_config, input_files, load_project, new_project, read_cases_table,
                     read_config, start_date, write_config)
from .inputs import (CROSS_SECTION_COLUMNS, MONOTONIC, check_cross_sections, fix_cross_sections, read_csv,
                     section_profile, set_section_parameter, write_csv, write_series, write_tributaries)
from .geometry import (ALONG_COLUMNS, BED_RIDGE_WARNING, GEOMETRY_COLUMNS, bed_ridge, build_geometry,
                       copy_downstream, crossing_sections, geometry_from_files, plot_geometry, plot_geometry_zoom,
                       prepare_base, prepare_geometry, prismatic_geometry, read_axis, read_xyz, sample_profiles, section_lines, section_points,
                       section_table, smooth_sections)
from .parameters import PARAMETER_COLUMNS, apply_parameters, prepare_parameters, read_profile
from .base_case import harmonic_tide, new_base_case, prepare_simulation, read_series
from .cases import (cases_overview, cases_to_table, create_case, folder_signature, prepare, write_cases_table,
                    write_overview)
from .run import barrier_executable, first_nan_time, has_time_steps, is_readable, run, run_case
from .read import (COMPARE_TOLERANCES, bank_width, compare, distance_to_mouth, extract_points, latest_output,
                   nearest_sections, read_output, read_project, tidal_mean, time_step_hours)
from .plot import (plot_along_channel, plot_boundaries, plot_comparison, plot_point_series,
                   plot_section_parameters)
from .postprocess import (all_sections, available_outputs, boundary_forcings, compare_outputs, compare_pairs,
                          comparison_pairs, external_outputs, extract, extract_output, extractions, load_points,
                          postprocess)
from .observations import (compare_with_observations, observation_comparison, plot_observations, read_observations,
                           station_sections)

__all__ = [
    "BarrierProject", "new_project", "load_project", "read_cases_table", "cases_to_table", "write_cases_table",
    "read_config", "write_config", "input_files", "start_date", "check_config", "TEMPLATE",
    "CROSS_SECTION_COLUMNS", "MONOTONIC", "read_csv", "write_csv", "write_series", "write_tributaries",
    "section_profile", "set_section_parameter", "check_cross_sections", "fix_cross_sections",
    "ALONG_COLUMNS", "read_axis", "read_xyz", "section_lines", "section_points", "sample_profiles", "section_table",
    "bed_ridge", "BED_RIDGE_WARNING", "smooth_sections", "copy_downstream", "crossing_sections", "build_geometry",
    "prismatic_geometry",
    "geometry_from_files", "GEOMETRY_COLUMNS", "plot_geometry", "plot_geometry_zoom", "prepare_geometry",
    "PARAMETER_COLUMNS", "apply_parameters", "read_profile", "prepare_parameters",
    "new_base_case", "harmonic_tide", "read_series", "prepare_simulation", "prepare_base",
    "create_case", "prepare", "cases_overview", "write_overview", "folder_signature",
    "barrier_executable", "first_nan_time", "has_time_steps", "is_readable", "run_case", "run",
    "COMPARE_TOLERANCES", "read_output", "bank_width", "latest_output", "distance_to_mouth", "time_step_hours", "tidal_mean",
    "nearest_sections", "extract_points", "compare", "read_project",
    "plot_point_series", "plot_along_channel", "plot_comparison", "plot_section_parameters", "plot_boundaries",
    "load_points", "postprocess", "extract", "extract_output", "extractions", "all_sections", "compare_pairs",
    "comparison_pairs",
    "compare_outputs", "external_outputs", "available_outputs", "boundary_forcings",
    "read_observations", "station_sections", "compare_with_observations", "plot_observations",
    "observation_comparison",
]

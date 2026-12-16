Models Module
=============

.. automodule:: environmentaltools.models
   :no-index:

The models module groups the set-up, execution and reading of numerical models.

Which model to use
------------------

.. list-table::
   :header-rows: 1
   :widths: 18 41 41

   * - Model
     - Use it for
     - Limitations
   * - SWAN (:mod:`~environmentaltools.models.swan`)
     - Spectral wave propagation in 2-D over real bathymetry (refraction,
       diffraction, nesting), batches of sea states.
     - Waves only: no currents or sediment transport.
   * - SWAN → COPLA → Kobayashi (:mod:`~environmentaltools.models.swan_copla`)
     - Sediment transport field in plan (2-D): longshore transport,
       circulation cells, effect of structures.
     - Depth-averaged currents: no undertow, so the offshore cross-shore
       transport of storms is underestimated. The bed is not updated (the
       result is the transport field; the bed change would need the sediment
       balance, ∂zb/∂t = −∇·q/(1−p)).
   * - CSHORE (:mod:`~environmentaltools.models.cshore`)
     - Cross-shore profiles: surf and swash zone, undertow, runup,
       overtopping and profile change (erosion, bars) during storms.
     - 1-D: each profile is solved independently assuming an alongshore
       uniform beach (∂/∂y = 0); no refraction/diffraction in plan, structures
       or circulation cells.
   * - BARRIER (:mod:`~environmentaltools.models.barrier`)
     - Tidal propagation and salt intrusion along an estuary or tidal river
       (1-D, cross-section averaged), over weeks to years.
     - No lateral or vertical structure (stratification, secondary
       currents); the channel is described by cross-section tables.

Both approaches are complementary. The sediment transport formula of
Kobayashi et al. (2008) used in SWAN → COPLA
(:func:`environmentaltools.processes.kobayashi_transport`) follows the
implementation of its authors in CSHORE; only the hydrodynamic fields come from
SWAN and COPLA instead of CSHORE.

SWAN
----

SWAN (https://swanmodel.sourceforge.io) is the spectral wave model of TU Delft.
The whole workflow runs from one project file, ``swan.yaml``
(``python -m environmentaltools.models.swan new <folder>`` creates one that
runs an idealised beach as it comes), in four blocks:

1. **The model**: the grids (regular, or curvilinear from Delft3D/RGFGRID
   ``.grd``/``.dep``; nested as in Delft3D-WAVE, with 2-D spectra on the whole
   perimeter of the nested grid), the boundaries of the outer grid (uniform or
   variable along them), physics, numerics and outputs (points, spectra, maps).
   ``inspect_grids`` finds the open-sea boundary.
2. **The cases**: the sea states table (``states: file``, one row per state)
   and, optionally, the variants table (``variants_file``: one row per variant,
   one column per changed key such as ``physics.wcap``). The cases are states ×
   active variants, one folder per variant (``<variant>/<state>``).
3. **The runs**: the executable, threads and where the results go (local run
   folder, results, archive of heavy maps).
4. **The analysis**: tables of points and convergence of every case and maps of
   chosen cases::

    from environmentaltools.models import swan

    cfg = swan.load_config("swan.yaml")
    swan.prepare(cfg)              # 2. one folder per case + cases_overview.xlsx to review them
    swan.run(cfg)                  # 3. where SWAN is installed (resumable)
    swan.postprocess(cfg)          # 4. convergence.xlsx, extract/ (points.xlsx, maps), compare/

or from the terminal: ``python -m environmentaltools.models.swan all swan.yaml``.
Each step only does what is pending: a case whose state or variant changed (or
every case, if the grids changed) is written again and run again; the rest are
kept. Example of the whole path on a synthetic beach, with every command and
what to check after it: ``examples/models.swan - E01 - synthetic_beach/``.

Step by step from scratch, from compiling SWAN to analysing the results (with
the minimal example and the common problems): :doc:`models/swan`.

.. toctree::
   :maxdepth: 1

   models/swan

.. currentmodule:: environmentaltools.models.swan

.. autosummary::
   :toctree: _autosummary

   new_project
   load_config
   prepare
   run
   postprocess
   map_cases
   compare_pairs
   compare_variants
   compare_observations
   model_series
   read_observations
   planar_beach
   write_overview
   read_variants_table
   check_config
   load_states
   inspect_grids
   boundary_distances
   swan_executable
   read_points
   read_map
   read_table
   read_print
   read_spectra
   read_spectra_case
   spectrum_parameters
   summary
   plot_grids
   plot_states
   plot_compare
   plot_compare_maps
   plot_map
   plot_case_maps
   plot_wave_field

SWAN → COPLA → Kobayashi
------------------------

Coupled workflow on regular grids defined in a parameter dict: SWAN on a
global and a nested local grid, COPLA for the wave-induced currents and the
sediment transport of Kobayashi et al. (2008)
(:func:`environmentaltools.processes.kobayashi_transport`)::

    from environmentaltools.models import swan_copla

    params = swan_copla.create_mesh_dictionary("params.xlsx", "values")
    global_db = swan_copla.create_db(params, bathymetry, "global")
    local_db = swan_copla.create_db(params, bathymetry, "local")
    swan_copla.create_project_directory(params, sea_states, global_db, local_db)
    for k, label in enumerate(sea_states.index):
        grid = swan_copla.nesting(k, label, params, sea_states)

.. currentmodule:: environmentaltools.models.swan_copla

.. autosummary::
   :toctree: _autosummary

   create_mesh_dictionary
   create_mesh
   create_xarray
   create_db
   create_project_directory
   write_swan_input
   write_copla_input
   run_swan
   run_copla
   nesting
   read_swan
   read_copla
   save_db
   clean

BARRIER
-------

BARRIER (https://github.com/mcobosb/Barrier) is the 1-D estuarine model of
M. Cobos. The whole workflow runs from one project file, ``barrier.yaml``
(``python -m environmentaltools.models.barrier new <folder>`` creates one that
runs an idealised channel as it comes), in four blocks:

1. **The model**: the base case (a folder with BARRIER's ``config.yaml`` and
   its CSV files), written from the sections ``geometry`` (the shape of the
   channel: a DEM and a channel axis, ``build_geometry``, an idealised
   channel, ``prismatic_geometry``, or the files of a geometry built
   elsewhere, ``geometry_from_files``), ``parameters`` (the calibration on
   that geometry: Manning n, Kh, Sf, β, ``apply_parameters``) and
   ``simulation`` (``new_base_case``: period, the condition of each end, the
   level or the discharge, and salinity), or
   brought from an existing model.
2. **The cases**: the base case with changes, in an Excel table
   (``cases_file``): one row per case and one column per change, named
   after the keys of ``barrier.yaml`` (e.g. ``parameters.nmann_scale``,
   ``simulation.courant_number``, ``config.<path in config.yaml>``); an
   empty cell means "as in the base case".
3. **The runs**: the executable and where the results go.
4. **The analysis**, in three modes: ``extract`` (any variable at any point),
   ``compare`` (pairs of runs) and ``observations`` (the cases against
   measurements, to calibrate).

Section ``x = 0`` is the upstream boundary and the last section is the mouth,
so it works for any channel::

    from environmentaltools.models import barrier

    project = barrier.load_project("barrier.yaml")
    barrier.prepare_base(project)  # 1. the base case (sections geometry, parameters and simulation)
    barrier.prepare(project)       # 2. create/update the cases + overview to review them
    barrier.run(project)           # 3. run the cases without result
    barrier.postprocess(project)   # 4. extract, compare and observations

or from the terminal: ``python -m environmentaltools.models.barrier all barrier.yaml``.
Each step only does what is pending: a case changed in the list (or a changed
base case) is created, run and postprocessed again; the rest are kept. Example
of the whole path on a synthetic channel, with every command and what to check
after it: ``examples/models.barrier - E01 - synthetic_channel/``.

Input files are written with every digit: rounding the geometry or the
along-channel data to 10 significant digits changes the water level by
decimetres.

Step by step from scratch, from compiling BARRIER to analysing the results
(with the minimal example and the common problems): :doc:`models/barrier`.

.. toctree::
   :maxdepth: 1

   models/barrier

.. currentmodule:: environmentaltools.models.barrier

.. autosummary::
   :toctree: _autosummary

   new_project
   load_project
   prepare
   run
   postprocess
   cases_overview
   read_cases_table
   write_cases_table
   create_case
   run_case
   barrier_executable
   extract
   extract_output
   load_points
   compare_pairs
   compare_with_observations
   read_observations
   station_sections
   plot_observations
   read_config
   check_config
   input_files
   read_csv
   write_csv
   write_series
   write_tributaries
   section_profile
   set_section_parameter
   check_cross_sections
   fix_cross_sections
   build_geometry
   prismatic_geometry
   geometry_from_files
   plot_geometry_zoom
   prepare_geometry
   apply_parameters
   read_profile
   prepare_parameters
   new_base_case
   harmonic_tide
   read_series
   prepare_simulation
   prepare_base
   read_axis
   read_xyz
   section_lines
   section_points
   sample_profiles
   section_table
   bed_ridge
   smooth_sections
   copy_downstream
   crossing_sections
   plot_geometry
   read_output
   bank_width
   read_project
   extract_points
   tidal_mean
   compare
   plot_point_series
   plot_along_channel
   plot_comparison
   plot_section_parameters
   plot_boundaries

Delft3D
-------

.. currentmodule:: environmentaltools.models.delft3d

.. autosummary::
   :toctree: _autosummary

   extract_wave_dat
   raw_files
   raw_files_point
   plot_grids
   plot_wave_field

CSHORE
------

.. currentmodule:: environmentaltools.models.cshore

.. autosummary::
   :toctree: _autosummary

   default_config
   write_input
   run
   read_output

CoastalME
---------

.. currentmodule:: environmentaltools.models.coastalme

.. autosummary::
   :toctree: _autosummary

   run

Deprecated names
----------------

These names still work, emit a ``DeprecationWarning`` and will be removed in
version 4.0:

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Old name
     - New name
   * - ``common.read_swan``, ``processes.read_swan``
     - ``models.swan_copla.read_swan``
   * - ``common.read_copla``, ``processes.read_copla``
     - ``models.swan_copla.read_copla``
   * - ``common.write_swan_input``, ``processes.write_swan``
     - ``models.swan_copla.write_swan_input``
   * - ``common.write_copla_input``, ``processes.write_copla``
     - ``models.swan_copla.write_copla_input``
   * - ``common.create_project_directory``, ``processes.directory``
     - ``models.swan_copla.create_project_directory``
   * - ``common.create_mesh_dictionary``, ``processes.create_mesh_dictionary``
     - ``models.swan_copla.create_mesh_dictionary``
   * - ``processes.create_db``, ``create_mesh``, ``create_xarray``
     - ``models.swan_copla.<same name>``
   * - ``processes.save_db``, ``clean``, ``nesting``
     - ``models.swan_copla.<same name>``
   * - ``processes.run_swan``, ``run_copla``
     - ``models.swan_copla.<same name>``
   * - ``common.cshore_config``
     - ``models.cshore.default_config``
   * - ``common.write_cshore_input``, ``processes.write_cshore``
     - ``models.cshore.write_input``
   * - ``common.read_cshore``, ``processes.read_cshore``
     - ``models.cshore.read_output``
   * - ``processes.run_cshore``
     - ``models.cshore.run``
   * - ``processes.run_coastalme``
     - ``models.coastalme.run``
   * - ``common.delft_raw_files``, ``processes.delft_raw_files``
     - ``models.delft3d.raw_files``
   * - ``common.delft_raw_files_point``, ``processes.delft_raw_files_point``
     - ``models.delft3d.raw_files_point``
   * - ``processes.extract_delft_wave_dat``
     - ``models.delft3d.extract_wave_dat``
   * - ``graphics.plot_delft_grids``
     - ``models.delft3d.plot_grids``
   * - ``graphics.plot_delft_wave_field``
     - ``models.delft3d.plot_wave_field``
   * - ``processes.sediment_transport_Kobayashi``
     - ``processes.kobayashi_transport``

Common utilities
----------------

.. currentmodule:: environmentaltools.models.common

.. autosummary::
   :toctree: _autosummary

   Grid
   read_delft_grd
   read_delft_dep
   find_executable
   library_environment
   run_process
   run_executable

SWAN: user guide
================

.. currentmodule:: environmentaltools.models.swan

This page explains how to set up, run and analyse SWAN with
``environmentaltools.models.swan``. After the installation and a quick start,
it follows the four blocks of the workflow, in the order of the work: the model
(grids, boundaries, physics and outputs), the cases, the runs and the analysis.
The reference of every function is in :doc:`../models` (section *SWAN*).

.. contents:: On this page
   :local:
   :depth: 2


What it does and limitations
----------------------------

SWAN (Simulating WAves Nearshore, TU Delft, https://swanmodel.sourceforge.io,
GPL) is a third-generation spectral wave model. It solves the action balance
equation of the directional wave spectrum over the bathymetry: shoaling,
refraction, diffraction (optional), wind growth, whitecapping, quadruplet and
triad interactions, bottom friction and depth-induced breaking, and the wave
set-up.

Use it to propagate sea states from deep water to the coast over real
bathymetry: wave height, period and direction at points or on maps, from a
batch of sea states (e.g. a selection with MDA to rebuild a long series), and
for sensitivity analyses of the physics (variants).

Limitations of the module:

- **Stationary runs.** Every case is one stationary computation
  (``MODE STATIONARY TWODIMENSIONAL``) for one sea state; time series are
  rebuilt from many cases (see `Coupling`_).
- **Waves only.** No currents, water levels other than a constant level per
  case, or sediment transport (see SWAN → COPLA → Kobayashi and CSHORE in
  :doc:`../models`).
- **Parametric boundaries.** The outer grid is forced with a parametric
  spectrum (JONSWAP or Pierson-Moskowitz, constant or variable along the
  boundary); nested grids are forced with the 2-D spectra of their parent. 2-D
  spectra from another model (e.g. a regional hindcast) are not read.
- **Structured grids.** Regular and curvilinear grids (Delft3D/RGFGRID
  ``.grd`` + ``.dep``); no unstructured meshes, obstacles or vegetation (they
  can be added as named commands, see `Physics and numerics`_, but the module
  does not check them).

Conventions used everywhere in the module:

- Directions are **nautical** (where the waves or the wind come from, clockwise
  from North), as in ``SET NAUTICAL``: inputs (``Dir``, ``DirV``) and outputs
  (``dir``).
- Depths are **positive downwards**; ``level`` is the water level added to
  them.
- Grid nodes are ``(i, j)``, as SWAN's ``ix, iy``; ``i = j = 0`` is the first
  node of the grid file.


Executable and installation
---------------------------

**The Python side.** The module is part of ``environmentaltools`` and needs
nothing beyond its base dependencies (``numpy``, ``pandas``, ``scipy``,
``matplotlib``, ``openpyxl``, ``pyyaml``). ``plot_wave_field`` also needs
``cartopy``.

**SWAN on macOS and Linux/WSL.** It is compiled from the source code of the
SWAN website with a Fortran compiler (gfortran), ``make`` and ``perl``::

    # macOS
    brew install gcc                                  # gfortran
    # Ubuntu / WSL
    sudo apt-get install build-essential gfortran perl

    curl -LO https://swanmodel.sourceforge.io/download/zip/swan4151.tar.gz
    tar xzf swan4151.tar.gz && cd swan4151
    make config                                       # writes macros.inc for this computer
    make omp                                          # OpenMP build (make ser: one thread); ~1 min
    # the executable is swan.exe (also on macOS and Linux)

On a Mac with Apple silicon (November 2026, gcc 16.2) it compiles without
errors in under a minute. The executable needs the gcc libraries of the
computer it was built on (``libquadmath``): build it again if gcc is removed or
upgraded, and use one build per computer.

**SWAN on Windows.** Either the ``swan_omp.exe`` that ships with Delft3D 4
(under ``…\x64\swan\bin`` or ``kernels\x64\bin``; the one used to validate the
module) or the Windows build of the SWAN website (``SWAN-41.51-Windows.exe``).

**Where the module looks for it** (:func:`swan_executable`), in this order:

1. the environment variable ``SWAN_EXE``;
2. ``executable`` in the project file: a path, or a list of paths (one per
   computer; the first that exists is used);
3. with ``executable: auto`` (the default), the first ``swan_omp.exe``,
   ``swan.exe``, ``swan_omp`` or ``swan`` found under ``search_dirs`` (e.g.
   ``C:/Program Files/Deltares``) or on the ``PATH``.

On Windows the folders with the Delft3D DLLs are added to the ``PATH`` of the
run (not the ``guis`` ones, which give the error 0xC0000139). The number of
OpenMP threads is ``threads`` of the project file or ``--threads`` (all cores by
default). SWAN reads its commands from a file called ``INPUT`` in the folder it
runs in; :func:`run` takes care of that.


Quick start
-----------

With SWAN installed (``SWAN_EXE`` set, see above), a new project runs as it
comes:

.. code-block:: bash

   python -m environmentaltools.models.swan new my_coast
   python -m environmentaltools.models.swan all my_coast/swan.yaml

``new`` (:func:`new_project`) creates ``my_coast/swan.yaml`` and
``my_coast/inputs/`` with the bathymetry of an idealised straight beach, three
sea states and four output points. The project file is the only file to edit;
it has four blocks, in the order of the work:

1. **The model**: grids and their boundaries, physics, numerics and outputs,
   the same in every case. As it comes, an outer grid of 30 × 8 km forced along
   its offshore side and a finer grid nested in it.
2. **The cases**: the sea states table (one row per state) and, optionally,
   the variants table (one row per change of the model). The cases are states ×
   variants.
3. **The runs**: the SWAN executable, threads and where the results go.
4. **The analysis**: which map figures to draw.

``all`` writes the cases, runs them and leaves the tables and figures in
``postprocess/`` (about half a minute). Then replace block 1 with your coast
(the grids and their bathymetry) and the tables of ``inputs/`` with your sea
states and points. The sections below explain each block.

**The steps**, from Python or from the terminal. Block 1 has no step of its
own: ``prepare`` writes it into every case. Every option of the project file is
explained in the file itself (``swan.TEMPLATE``)::

    from environmentaltools.models import swan

    cfg = swan.load_config("swan.yaml")
    swan.prepare(cfg)          # 2. one folder per case + cases_overview.xlsx to review them
    swan.run(cfg)              # 3. run the cases without result
    swan.postprocess(cfg)      # 4. points.xlsx, convergence.xlsx, maps of chosen cases

.. code-block:: bash

   python -m environmentaltools.models.swan prepare swan.yaml
   python -m environmentaltools.models.swan run swan.yaml [--case NAME] [--variant NAME] [--filter TEXT] [--threads N] [--again]
   python -m environmentaltools.models.swan postprocess swan.yaml [--again]
   python -m environmentaltools.models.swan all swan.yaml

Every step only does what is pending: change a row of a table and the same
calls write, run and postprocess those cases again, leaving the rest untouched.


Block 1: the model
------------------

Grids and bathymetry
~~~~~~~~~~~~~~~~~~~~

Each grid of ``grids:`` is one SWAN computation per case, in order: a grid
nested in another one runs after it. A grid is either

- **curvilinear**: ``grd`` (Delft3D/RGFGRID grid file) and ``dep`` (depth at
  the nodes, positive downwards), or
- **regular**: ``regular: {xp, yp, alp, dx, dy, nx, ny}`` (origin, rotation of
  the x axis in degrees counter-clockwise from East, spacing and number of
  nodes along x and y).

Without ``dep``, ``bathymetry: {file, columns, positive_down, method}``
interpolates xyz points (any text file, or a csv) onto the nodes. Dry nodes are
written with ``set: depmin`` (0.05 m), as Delft3D-WAVE does.

**Nesting.** A grid with ``nested_in: <parent>`` is forced by the 2-D spectra
of its parent on **every node of its perimeter**, in the order of
Delft3D-WAVE: the parent writes them (``SPEC2D ABS``) and the nested grid reads
them (``BOUN NEST … CLOSED``). Coordinates, bathymetry and nesting points are
the same as those of Delft3D-WAVE for the same grids.

**An idealised coast.** :func:`planar_beach` writes the xyz bathymetry of a
straight beach with a constant slope (the coast along x); the project of
:func:`new_project` uses it. Useful to try settings before having the real
grids.

Boundaries
~~~~~~~~~~

A grid that is not nested needs ``boundaries:``, a list of the stretches where
the sea state of each case enters:

- ``side: S`` — a whole side of the grid (``N``, ``NW``, ``W``, ``SW``, ``S``,
  ``SE``, ``E``, ``NE``, in the sense of SWAN's ``BOUN SIDE``);
- ``segment_ij: [i1, j1, i2, j2]`` — from one node to another;
- ``segment_xy: [[x1, y1], [x2, y2], …]`` — through points;
- with ``variable:``, the sea state changes along the stretch:
  ``[{s: 0, hs: 0.78, dir: 19}, {s: 36747, hs: 1.0}]`` (``s`` = distance in m
  from its first point; ``hs`` and ``tp`` are factors on the state; ``dir`` an
  offset in degrees). :func:`boundary_distances` gives the distances of a
  ``segment_ij``.

**Which stretch is the open sea.** :func:`inspect_grids` reads the grids of the
project file (``boundaries`` can still be missing) and draws and lists every
stretch of water along their sides with its ``segment_ij``, depths and
length::

    swan.inspect_grids("swan.yaml", points="inputs/points.csv",
                       file_name="grids.png", table_file="stretches.xlsx")

The open-sea boundary is usually the longest, deepest stretch; short or shallow
ones are coast, harbours or river mouths.

**Lateral sides.** A side that is not forced lets no energy in: its shadow, a
wedge of the wave direction ± ~30° from where the boundary meets the coast,
spreads into the grid. Force every open-sea side, or make the outer grid wide
enough for the shadow to stay away from the nested grids and the points (the
template does the latter). :func:`plot_grids` draws the grids, the forced
stretches and the points.

Physics and numerics
~~~~~~~~~~~~~~~~~~~~

``physics:`` and ``numerics:`` are **named SWAN commands**, written in the
command file verbatim and in this order. The names only serve to change or
remove one in a variant (``physics.wcap = WCAP KOMEN delta=1``; ``off`` or
``null`` removes it), so any other SWAN command can be added. The defaults are
the stationary set-up of SWAN 41.51 validated against Delft3D-WAVE 4.07 (see
`Validation and minimal example`_):

.. list-table::
   :header-rows: 1
   :widths: 22 40 38

   * - Name
     - Command
     - Process
   * - ``gen3``
     - ``GEN3 KOMEN DRAG WU``
     - Wind growth and whitecapping (Komen), wind drag of Wu
   * - ``wcap``
     - ``WCAP KOMEN delta=0``
     - Whitecapping coefficients (Delft3D-WAVE 4.07 writes ``delta=1``)
   * - ``breaking``
     - ``BREAK CON 1.00 0.73``
     - Depth-induced breaking (Battjes and Janssen), α = 1, γ = 0.73
   * - ``friction``
     - ``FRIC JON 0.067``
     - Bottom friction (JONSWAP), coefficient in m²/s³
   * - ``limiter``
     - ``LIM 10 1``
     - Action limiter
   * - ``setup``
     - ``SETUP``
     - Wave-induced set-up (changes the depth of the outputs)
   * - ``dir`` (numerics)
     - ``NUM DIR cdd=0.50 SIGIM css=0.50``
     - Numerical diffusion in direction and frequency
   * - ``accur`` (numerics)
     - ``NUM ACCUR 0.02 0.02 0.02 97.0 50``
     - Stop when 97 % of the wet nodes meet the criteria, or after 50
       iterations

``spectral_grid`` (36 directions, 25 frequencies from 0.05 to 1 Hz), ``set``
(level, North direction, ``depmin``, gravity, density) and
``boundary_spectrum`` (JONSWAP γ = 3.3, peak period, directional spreading as
a power of cos, 4) complete the model.

What each grid writes
~~~~~~~~~~~~~~~~~~~~~

``outputs:`` says what each grid writes:

- ``points``: a csv with ``name, x, y`` (grid coordinates). Every grid that
  contains a point writes it (``points_<grid>.tab``) with the quantities of
  ``point_quantities`` (default: ``XP, YP, DEPTH, HSIGN, TPS, DIR, DSPR,
  WIND``); with ``point_spectra: true`` also their 2-D spectra
  (``spec_<grid>.sp2``).
- ``maps``: per grid, the quantities on every node (or a ``subgrid: [ix1, ix2,
  iy1, iy2]``) in ``map_<grid>.tab``. ``store: archive`` keeps a heavy map only
  in ``archive_dir`` of the computing machine (block 3).
- ``figures: {quantity: hs, dpi: 120, n_arrows: 20}``: a PNG of the maps of
  every case, drawn by ``run`` on the computing machine and copied with the
  results (useful when the maps stay archived).


Block 2: the cases
------------------

Sea states and variants
~~~~~~~~~~~~~~~~~~~~~~~

**Sea states** (``states: file``, csv or Excel; ``states: sheet`` for a sheet):
one row per state and one case per state. ``states: id`` is the column with the
name of the state (the name of its folder) and ``states: columns`` maps the
columns of the table to the ones the module uses:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Column
     - Meaning
   * - ``Hs``, ``Tp``
     - Significant wave height (m) and peak period (s) at the boundary.
   * - ``Dir``
     - Mean wave direction (°, nautical).
   * - ``Vv``, ``DirV``
     - Wind speed (m/s) and direction (°, nautical); optional. Speeds below
       ``min_wind`` (0.01 m/s) are raised to it: SWAN 41.51 fails with 0 m/s.
       Without wind, ``Vv = 0`` and ``DirV = Dir``.
   * - ``spreading``, ``level``
     - Optional: directional spreading of the boundary spectrum and water level
       (m) of that state; else those of the project file.

Other columns (a date, a weight…) are allowed and ignored. The states usually come from a long series reduced to a few hundred cases with the
maximum dissimilarity algorithm
(:func:`~environmentaltools.temporal.maximum_dissimilarity_algorithm`);
the series, from a hindcast or a buoy (see :doc:`../download`).

**Variants** (optional): changes of the model run with every state, e.g. to
calibrate or for a sensitivity analysis. In a table (``variants_file``: column
``variant`` and one column per changed key written with dots, e.g.
``physics.wcap``, ``boundary_spectrum.spreading_value``, ``numerics.accur``;
empty cell = as in the project file, ``off`` removes a command;
:func:`read_variants_table`) or under ``variants:`` in the project file.
``active_variants`` chooses which ones are prepared and run (all by default).
The grids cannot change in a variant (that is another project).

The cases are every state × every active variant, one folder per variant:
``<variant>/<state>`` (without variants, just ``<state>``). Switching a variant
on or off leaves the cases of the others as they are.

Preparing the cases
~~~~~~~~~~~~~~~~~~~

The step ``prepare`` (:func:`prepare`) builds every case in memory and compares
it with the one on disk: a case whose state or variant changed is written again
(every case, if the grids or the points changed) and its result becomes
pending; the rest are kept. It writes:

- ``cases_dir/_common/``: the grid and bottom files, the nesting points and
  the output points;
- ``cases_dir/cases.csv``: one row per case with its state, variant and status;
- ``cases_dir/<case>/``: one command file per grid (``INPUT_<k>_<grid>``, in
  the order they run) and ``case.json`` (state, variant, stages);
- ``cases_overview.xlsx`` (:func:`write_overview`): the cases with their state
  and status and the variants side by side. **Review it before running.**

Key parameters and calibration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Parameter
     - Effect
   * - ``physics.wcap`` (``delta``)
     - Whitecapping: wave height and period in deep and intermediate water,
       mostly for wind seas. ``delta=0`` and ``delta=1`` are the two usual
       Komen settings.
   * - ``physics.breaking`` (γ)
     - Wave height in the surf zone: Hs/h stays around 0.5–0.6 in shallow
       water with γ = 0.73.
   * - ``physics.friction``
     - Dissipation over a wide shallow shelf; lower values (0.038, proposed for
       swell) dissipate less.
   * - ``boundary_spectrum``
     - Shape (γ of JONSWAP) and directional spreading of the incoming waves:
       the spreading controls how much energy reaches sheltered areas.
   * - ``spectral_grid``
     - Directional resolution (10° with 36 directions) and frequency range:
       ``fmin`` must be well below the peak frequency of the longest swell.
   * - ``numerics.accur``
     - Convergence: the percentage of wet nodes and the maximum number of
       iterations.
   * - Grid spacing
     - Resolution of the surf zone and of the features that refract the
       waves: a coarse outer grid and finer nested grids around the points.

**Calibration with the workflow.** Each trial is a row of the variants table,
run first on a small sample of states (``--filter``, ``--case``, or a short
states table) and then on all of them. Comparing with **measurements** is done
outside the workflow: :func:`read_points` gives every case × grid × point with
its sea state, ready to compare with a buoy, e.g. by direction sectors.


Block 3: the runs
-----------------

Running
~~~~~~~

The step ``run`` (:func:`run`) runs the cases without ``done.json`` of the
active variants, one after the other. For each case it copies the case and the
``_common`` files to a local folder (``run_dir``, by default ``_run`` next to
``results_dir``), runs every grid in order and copies the outputs to
``results_dir/<case>``. A case is finished when every grid wrote its outputs;
if the **first** case fails, the batch stops (the other cases would fail the
same way). One line per case goes to ``results_dir/run_log.csv``.

- ``--case NAME``, ``--variant NAME``, ``--filter TEXT``: only some cases;
  ``--again``: repeat finished ones.
- ``timeout_hours``: limit per grid and case.
- ``keep_run_dir: true``: keep the local run folder of finished cases (it is
  deleted by default); a failed case keeps it, to look at it.
- ``run_dir`` on a local disk and ``results_dir`` on a network or synced
  folder is the usual set-up: SWAN computes locally and only what is useful is
  copied.

Outputs
~~~~~~~

In ``results_dir/<case>/``:

- ``points_<grid>.tab``, ``map_<grid>.tab``, ``spec_<grid>.sp2``: the tables
  and spectra of `What each grid writes`_ (block 1);
- ``PRINT_<grid>``, ``Errfile_<grid>``: SWAN's report and errors (first place
  to look when a case fails), and ``screen_<grid>.log``: the screen output;
- ``INPUT_<k>_<grid>`` and ``case.json``: what was run;
- ``done.json``: marks the case as finished (minutes and return code per grid).

Columns of the tables (:func:`read_table` names them after the SWAN
quantities; exception values become ``NaN``):

.. list-table::
   :header-rows: 1
   :widths: 24 50 26

   * - Column (quantity)
     - Meaning
     - Units
   * - ``x``, ``y`` (``XP``, ``YP``)
     - Coordinates, with 4 significant digits only
     - m
   * - ``depth`` (``DEPTH``)
     - Depth, including the level and the set-up
     - m
   * - ``hs`` (``HSIGN``)
     - Significant wave height
     - m
   * - ``tps``, ``tm01``, ``tm02`` (``TPS``, ``TM01``, ``TM02``)
     - Smoothed peak period, mean periods
     - s
   * - ``dir``, ``pdir`` (``DIR``, ``PDIR``)
     - Mean and peak direction (nautical)
     - °
   * - ``dspr`` (``DSPR``)
     - Directional spreading
     - °
   * - ``wlength``, ``steepw``, ``qb``
     - Mean wave length, steepness, fraction of breaking waves
     - m, –, –
   * - ``setup``, ``ubot``, ``dissip``
     - Wave set-up, orbital velocity at the bottom, dissipation
     - m, m/s, W/m²
   * - ``wind_x``, ``wind_y`` (``WIND``)
     - Wind velocity components
     - m/s

The XP/YP of a table keep only 4 significant digits (in UTM, ±50 m in x and
±500 m in y): to place map values, use the grid coordinates, as the figures of
the module do.


Block 4: the analysis
---------------------

Postprocessing, data extraction and figures
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The step ``postprocess`` (:func:`postprocess`) writes in ``postprocess_dir``,
only when there are new results or the project file changed:

- ``points.xlsx``: every finished case × grid × point, with the output
  quantities and the sea state of the case (:func:`read_points`);
- ``convergence.xlsx``: one row per case and grid with the accuracy reached,
  the iterations, the errors and warnings of ``PRINT`` and the minutes
  (:func:`summary`);
- ``maps/<case>.png``: the maps of the cases listed in
  ``postprocess: maps: cases`` (:func:`plot_case_maps`); a state without
  variant (``storm``) stands for that state in every active variant
  (:func:`map_cases`).

**Review** ``convergence.xlsx``: calm states (Hs ~0.2 m) often use up the
iterations without reaching the required percentage.

The same from code::

    points = swan.read_points(cfg)                       # long table: case, grid, point, hs, tps, dir…
    hs = points[points.grid == "inner"].pivot_table(index="case", columns="point", values="hs")
    conv = swan.summary(cfg)
    m = swan.read_map(cfg, "storm", "inner")             # one row per node
    spec = swan.read_spectra_case(cfg, "storm", "inner") # 2-D spectra at the points
    swan.spectrum_parameters(spec)                       # Hs, Tp and mean direction of each spectrum

    swan.plot_map(cfg, "storm", "inner", "hs")           # one map with direction arrows
    swan.plot_case_maps(cfg, "storm", file_name="storm.png")   # every map of a case
    swan.plot_wave_field(cfg, "storm", "inner", fname="storm_publication.png")

The map figures use the coordinates of the grid (not the XP/YP of the tables),
leave land and dry nodes blank and label the colour bar with the quantity and
its units. :func:`plot_wave_field` draws the same publication figure as
:func:`~environmentaltools.models.delft3d.plot_wave_field` (cartopy basemap,
coastline, arrows scaled by the field), so Delft3D and SWAN figures can be put
side by side.


Coupling
--------

The module is not coupled online with other models of the repository. The
links are through tables:

- **Upstream of SWAN (sea states).** Offshore series from a hindcast or a buoy
  (:doc:`environmentaltools.download <../download>`: ERA5, Copernicus Marine),
  reduced to the cases with
  :func:`~environmentaltools.temporal.maximum_dissimilarity_algorithm`.
- **Downstream of SWAN (series at the coast).** ``points.xlsx`` gives the
  propagated state of every case at every point; the whole series at a point is
  rebuilt from the cases with radial basis functions
  (:func:`~environmentaltools.temporal.reconstruction`). The
  series feed the statistics of :doc:`environmentaltools.temporal <../temporal>`.
- **Currents and sediment transport.** ``environmentaltools.models.swan_copla``
  is a separate workflow (SWAN → COPLA → Kobayashi transport) on regular grids;
  cross-shore profiles during storms are better solved with CSHORE (see
  :doc:`../models`).
- **Delft3D-WAVE.** Same grids, nesting and figures, so a Delft3D-WAVE project
  can be run with SWAN directly (with every SWAN option available, e.g. the
  whitecapping ``delta``) and compared.


Validation and minimal example
------------------------------

**Validation of the module.** The tests (``tests/test_models_swan.py``) do not
need SWAN: they check the grids and their perimeter, the command files, the
creation and update of cases and variants, the readers, the postprocessing, the
figures and the command line (the run is replaced by a fake executable). The
module was also validated against Delft3D-WAVE 4.07 (its SWAN 41.51) with the
nested curvilinear grids of a real coast (Zonation and bias article, 2026):
the grid coordinates, bathymetry and nesting points are identical to those of
Delft3D-WAVE, and the results at the points agree within ±0.4 %.

**Minimal example.** The project of ``new``: a straight beach with a constant
slope (40 m deep at the offshore boundary, coast 8 km away), an outer grid of
30 × 8 km (250 m) forced along its offshore side, a grid of 4 × 5 km (50 m)
nested in it, three sea states and four points along a cross-shore profile at
20, 10, 5 and 2 m depth. It runs the whole workflow in about half a minute:

.. literalinclude:: swan_files/minimal_example.py
   :language: python

Expected result (SWAN 41.51 built with gfortran on macOS, 2 threads): every
grid converges, without errors. Hs (m) and mean direction (°) on the nested
grid::

   point      P02   P05   P10   P20
   case
   calm      0.86  0.88  0.89  0.95
   moderate  1.09  2.24  2.43  2.45
   storm     1.20  2.66  4.09  4.11

   point       P02    P05    P10    P20
   case
   calm      180.0  180.0  180.0  180.0
   moderate  187.0  188.0  192.0  196.0
   storm     184.0  181.0  172.0  169.0

The states are calm (Hs 1 m, Tp 7 s, from 180°, no wind), moderate (2.5 m,
10 s, 200°, wind 10 m/s) and storm (4 m, 12 s, 165°, wind 15 m/s). The waves
refract towards the normal to the coast (180°), break in shallow water (Hs/h
around 0.5 at 2 m depth) and the storm grows slightly with the wind before
breaking. ``postprocess/maps/storm.png`` shows the storm on the nested grid.


Common problems
---------------

**"SWAN could not be started (Exec format error)"**: the executable was built
for another system (e.g. a Linux build on macOS). The case is marked as failed
and, being the first one, the batch stops. Give one path per computer in
``executable`` (list) or set ``SWAN_EXE``.

**"SWAN executable not found"**: neither ``SWAN_EXE``, ``executable`` nor
``auto`` (``search_dirs`` and the ``PATH``) found it.

**"Illegal keyword: STATIONA" at the end of PRINT, as an error of every case**:
command files written by earlier versions of the module end with
``COMPUTE STATIONARY``. In stationary mode SWAN only reads that keyword with
some compilers; a gfortran build computes and then stops with this error. The
results are right; ``prepare`` writes the cases again with ``COMPUTE``.

**The first case fails with a "missing outputs" error**: SWAN stopped before
writing its tables. Look at ``PRINT_<grid>`` and ``Errfile_<grid>`` in
``results_dir/<case>`` (the run folder is also kept). Typical causes: a named
command of ``physics``/``numerics`` that this SWAN version does not accept (they
are written verbatim), or 0 m/s of wind with SWAN 41.51 because the wind columns
are not where ``states: columns`` says (the module raises the speeds it reads to
``min_wind``).

**Error 0xC0000139 on Windows**: SWAN found the DLLs of the Delft3D GUI. The
module only adds the DLL folders of the computational kernel; check that
``SWAN_EXE`` or ``executable`` point to the kernel executable.

**Calm states do not converge** (``converged`` false in ``convergence.xlsx``):
the 50 iterations of ``NUM ACCUR`` are used up before 97 % of the nodes meet
the criteria. Their results are usually fine; raise the iterations in a variant
if needed.

**A shadow along a side of the grid**: that side is not forced (see
`Boundaries`_). Force it, or widen the outer grid.

**Land looks like very shallow water with Hs ≈ 0 in the outputs**: dry nodes
are written with ``depmin``, and with ``SETUP`` SWAN gives them a small depth.
The figures take land from the input bathymetry.

**Directions turned by 90° or 180°**: the tables of the module are nautical
(``SET NAUTICAL``). Outputs of Delft3D-WAVE extracted from NetCDF can be
Cartesian; do not convert SWAN outputs again.

**Every case is written and run again**: the grids, the bathymetry or the
points changed (``prepare`` prints why). A changed row only redoes its cases.

**Reading the results stops for minutes on a synced folder** (Synology Drive,
OneDrive with files on demand): the files are not on the computer. Make them
available offline before reading many cases.

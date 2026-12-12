SWAN: user guide
================

.. currentmodule:: environmentaltools.models.swan

This page takes you from nothing to the results of SWAN for your coast, in
twelve steps, in the order of the work: install the model, check that it runs,
prepare your data, build the model, define the cases, run them and analyse
them. Every step says what you need, what you do, what you get and how to check
it before going on. The annexes at the end hold the details: the SWAN files,
the outputs, the parameters, the common problems, every option. The reference of every
function is in :doc:`../models` (section *SWAN*).

.. contents:: On this page
   :local:
   :depth: 1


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
  rebuilt from many cases (see `Annex E. Coupling`_).
- **Waves only.** No currents, water levels other than a constant level per
  case, or sediment transport (see SWAN → COPLA → Kobayashi and CSHORE in
  :doc:`../models`).
- **Parametric boundaries.** The outer grid is forced with a parametric
  spectrum (JONSWAP or Pierson-Moskowitz, constant or variable along the
  boundary); nested grids are forced with the 2-D spectra of their parent. 2-D
  spectra from another model (e.g. a regional hindcast) are not read.
- **Structured grids.** Regular and curvilinear grids (Delft3D/RGFGRID
  ``.grd`` + ``.dep``); no unstructured meshes, obstacles or vegetation (they
  can be added as named commands, see step 7, but the module does not check
  them).

Conventions used everywhere in the module:

- Directions are **nautical** (where the waves or the wind come from, clockwise
  from North), as in ``SET NAUTICAL``: inputs (``Dir``, ``DirV``) and outputs
  (``dir``).
- Depths are **positive downwards**; ``level`` is the water level added to
  them.
- Grid nodes are ``(i, j)``, as SWAN's ``ix, iy``; ``i = j = 0`` is the first
  node of the grid file.


The steps at a glance
---------------------

.. list-table::
   :header-rows: 1
   :widths: 6 34 30 30

   * - Step
     - What you do
     - How
     - What you check
   * - 1
     - `Step 1. Compile SWAN`_
     - ``make``, once per computer (or Delft3D on Windows)
     - ``swan.exe`` runs
   * - 2
     - `Step 2. Install environmentaltools and point it to SWAN`_
     - ``pip``; ``SWAN_EXE``
     - ``--help`` answers
   * - 3
     - `Step 3. Check the installation with the idealised beach`_
     - ``new`` + ``all``
     - every grid converges, Hs as described
   * - 4
     - `Step 4. Prepare your data`_ (outside the workflow)
     - your own tools
     - the checklist of each input
   * - 5
     - `Step 5. Create your project and describe the grids`_
     - ``new``; section ``grids`` of ``swan.yaml``
     - —
   * - 6
     - `Step 6. Check the grids and choose the boundaries`_
     - ``inspect``; ``boundaries``
     - ``grids.png``, ``grids_stretches.xlsx``, ``grids_boundaries.png``
   * - 7
     - `Step 7. Set the physics and the outputs`_
     - ``physics``, ``numerics``, ``outputs``
     - —
   * - 8
     - `Step 8. Define the cases`_
     - the sea states table; the variants table (optional)
     - one row per state, one per variant
   * - 9
     - `Step 9. Prepare the cases and review them`_
     - ``prepare``
     - ``cases_overview.xlsx``, the command files
   * - 10
     - `Step 10. Run the cases`_
     - ``run``
     - ``OK`` per case; ``PRINT`` if not
   * - 11
     - `Step 11. Analyse the results`_
     - ``postprocess``
     - ``convergence.xlsx``, ``extract/`` (``points.xlsx``, maps), ``compare/``
   * - 12
     - `Step 12. Change something and run again`_
     - the same steps, or ``all``
     - only what changed is redone

Every command of the steps is ``python -m environmentaltools.models.swan
<step> swan.yaml``; the same steps are functions for Python (see
`Annex F. The workflow from Python`_).


Step 1. Compile SWAN
--------------------

:You need: on macOS, conda (e.g. `Miniforge <https://github.com/conda-forge/miniforge>`_);
   on Linux/WSL, a Fortran compiler (gfortran), ``make`` and ``perl``; on
   Windows, nothing to compile.
:You get: the executable ``swan.exe`` (``swan_omp.exe`` on Windows).

**macOS.** The compiler, ``make`` and ``perl`` come in a conda environment of
their own, without administrator rights and without touching the system.
Create it once per computer::

    mamba create -n swan-build -c conda-forge fortran-compiler make perl

Then download the source code of the SWAN website and compile it, with the
environment active::

    conda activate swan-build
    curl -LO https://swanmodel.sourceforge.io/download/zip/swan4151.tar.gz
    tar xzf swan4151.tar.gz && cd swan4151
    make config                                       # writes macros.inc for this computer
    make omp LIBS_OMP=                                # OpenMP build (make ser: one thread); ~30 s
    conda deactivate
    # the executable is swan.exe

- ``LIBS_OMP=`` removes the option ``-static-libgcc`` that ``make config``
  writes on macOS: with it, the linker looks for a static OpenMP library that
  conda does not have (``ld: file not found: libgomp.a``).
- The executable keeps the path to the libraries of the environment
  (``libgfortran``, ``libomp``): it runs without activating the environment,
  but do not remove the environment.
- **Not with Homebrew**: it works (``brew install gcc``, then ``make config``
  and ``make omp``), but the executable depends on the gcc of the whole
  computer and breaks when Homebrew upgrades or removes it.

**Linux/WSL.** The system packages, then the same commands::

    sudo apt-get install build-essential gfortran perl
    curl -LO https://swanmodel.sourceforge.io/download/zip/swan4151.tar.gz
    tar xzf swan4151.tar.gz && cd swan4151
    make config && make omp

Use one build per computer: a binary built on WSL/Linux does not run on macOS
and vice versa.

Checked on macOS (Apple silicon) on 2026-12-09: a new environment (gfortran
15.3 of conda-forge), compiled with OpenMP in 30 s; step 3 runs, every grid
converges and the results are the same as with a build of Homebrew's gcc.

**Windows.** Either the ``swan_omp.exe`` that ships with Delft3D 4 (under
``…\x64\swan\bin`` or ``kernels\x64\bin``; the one used to validate the module)
or the Windows build of the SWAN website (``SWAN-41.51-Windows.exe``).

:Check: run ``swan.exe`` in an empty folder: it stops at once and writes in
   ``Errfile`` ``Terminating error: Input file missing`` (SWAN reads its
   commands from a file called ``INPUT``; the module writes it).


Step 2. Install environmentaltools and point it to SWAN
-------------------------------------------------------

:You need: Python ≥ 3.12 and the executable of step 1.
:You get: the module ``environmentaltools.models.swan``, which finds SWAN by
   itself.

Install the package in an environment of its own (see :doc:`../installation`);
the SWAN module needs only the base dependencies (:func:`plot_wave_field` also
needs ``cartopy``)::

    conda create -n environmentaltools python=3.12
    conda activate environmentaltools
    pip install -e /path/to/environmentaltools        # a clone of the repository

Then tell it where SWAN is. The module looks for it (:func:`swan_executable`)
in this order:

1. the environment variable ``SWAN_EXE``
   (``export SWAN_EXE=/path/to/swan4151/swan.exe``, e.g. in your
   ``~/.zshrc``);
2. ``executable`` in the project file: a path, or a list of paths, one per
   computer (the first that exists is used);
3. with ``executable: auto`` (the default), the first ``swan_omp.exe``,
   ``swan.exe``, ``swan_omp`` or ``swan`` found under ``search_dirs`` (e.g.
   ``C:/Program Files/Deltares``) or on the ``PATH``.

On Windows the folders with the Delft3D DLLs are added to the ``PATH`` of the
run (not the ``guis`` ones, which give the error 0xC0000139).

:Check: ``python -m environmentaltools.models.swan --help`` lists the steps
   (``new``, ``inspect``, ``prepare``, ``run``, ``postprocess``, ``all``).


Step 3. Check the installation with the idealised beach
-------------------------------------------------------

:You need: steps 1 and 2.
:You get: a project that runs as it comes, to see the whole workflow before
   using your data. If something fails later, you will know it is the data, not
   the installation.

.. code-block:: bash

   python -m environmentaltools.models.swan new swan_demo
   python -m environmentaltools.models.swan all swan_demo/swan.yaml --threads 2

- ``new`` (:func:`new_project`) writes the project file
  ``swan_demo/swan.yaml`` and, in ``swan_demo/inputs/``, the bathymetry of a
  straight beach with a constant slope (``bathymetry.xyz``, 40 m deep at the
  offshore boundary, coast 8 km away; :func:`planar_beach`), three sea states
  (``states.csv``: calm, moderate, storm) and four output points along a
  cross-shore profile at 20, 10, 5 and 2 m depth (``points.csv``). The model
  has an outer grid of 30 × 8 km (250 m) forced along its offshore side and a
  grid of 4 × 5 km (50 m) nested in it.
- ``all`` prepares the cases, runs them and analyses them (the steps
  ``prepare``, ``run`` and ``postprocess``). About 20 s with 2 threads;
  ``--threads`` sets how many cores SWAN uses (all by default).

What you write stays next to ``swan.yaml``; what the steps write goes in
``outputs/``, one folder per step, in the order of the work:

.. code-block:: text

   swan_demo/
     swan.yaml             you edit it (the four blocks)
     inputs/               your data (bathymetry, sea states, points)
     outputs/              written by the steps: delete it and run 'all' to start again
       1_inspect/          step inspect: the grids and their boundaries (step 6)
       2_prepare/          step prepare: one folder per case, cases_overview.xlsx, states.png
       3_run/              step run: the results of each case
       4_postprocess/      step postprocess: convergence.xlsx and one folder per mode of the analysis

Each of them can go anywhere, with its key in ``swan.yaml``: ``inspect_dir``,
``cases_dir``, ``results_dir`` and ``postprocess_dir`` (e.g. the results on a
large local disk, the rest in a synced folder).

:Check: the screen ends with ``OK`` for the three cases;
   ``outputs/4_postprocess/convergence.xlsx`` has every grid of every case
   converged (``converged`` true, ``errors`` 0), and
   ``outputs/4_postprocess/extract/`` has ``points.xlsx`` and
   ``maps/storm.png``.

The project file ``swan.yaml`` is the only file you edit from now on. Every
option is explained in the file itself, in four blocks in the order of the
work: **1 the model** (grids, boundaries, physics, numerics and outputs, the
same in every case), **2 the cases** (sea states × variants), **3 the runs**
and **4 the analysis**. The next steps fill them for your coast.

**Steps 4 to 12 done once.** The folder
``examples/models.swan - E01 - synthetic_beach/`` of the repository is a
project that follows them on a synthetic coast (a straight beach with parallel
depth contours, one sea state, one case): ``make_inputs.py`` (step 4),
``swan.yaml`` as it is after steps 5 to 8 and a
``README.md`` with the command of each step and what to check in the files it
writes.


Step 4. Prepare your data
-------------------------

:You need: the data of your coast.
:You get: the input files of the model, in ``inputs/`` of your project (step 5).

This step is done **outside the workflow** and is the only one that depends on
your site: the workflow takes the inputs below as they are, so they must meet
their checklist. Each project prepares them with its own scripts (and, where
they help, other modules of ``environmentaltools``) and keeps those scripts
with the project.

**The grids.** Decide how many grids and where: a coarse outer grid that
reaches deep water and the open-sea boundary, and finer grids nested in it
around the area of interest. Two kinds:

- **regular**: just its origin, rotation, spacing and number of nodes, written
  in ``swan.yaml`` (step 5);
- **curvilinear**: drawn with Delft3D RGFGRID (``.grd``), usually with its depth
  (``.dep``, positive downwards). An existing Delft3D-WAVE project gives them
  as they are.

Checklist: projected coordinates in metres, the same in every grid, the
bathymetry and the points; every nested grid inside its parent; the outer grid
wide enough that its lateral sides stay away from the nested grids (see step
6).

**The bathymetry** (for grids without ``.dep``). xyz points interpolated onto
the nodes. Checklist:

- **one text file** (or csv) with x, y and depth or elevation in columns
  (``columns`` tells which; ``positive_down: false`` for elevations);
- in the coordinates of the grids;
- **depths from the reference of the water level**: ``set: level`` and the
  ``level`` of each state are added to them;
- **covers every grid completely**: the nodes outside the cloud of points take
  the depth of the nearest point, so a grid that reaches beyond the data gets a
  false bottom there (:func:`inspect_grids` and ``prepare`` warn how many nodes
  of each grid did);
- land included (negative depths) where the grids reach the coast: dry nodes
  are written with ``set: depmin``.

When the bathymetry comes from several sources (e.g. a nautical chart offshore
and a survey near the coast), combining them is part of this step: bring them
to the same coordinates and datum, decide which one rules where and how they
join, and save the result as one file.

**The sea states.** A table (csv or Excel), one row per state, with an id and,
at the open-sea boundary: Hs (m), Tp (s), mean direction (° nautical) and,
optionally, wind speed (m/s) and direction (° nautical), directional
spreading and water level. Checklist: directions nautical (coming from); one
id per row, also the name of its folder; a date per row when the states are
instants of a series (no date repeated). How the table is made is up to you:
one state; every instant of a short series (a storm hour by hour: its cases
are then a time series, step 8); or a long series (a hindcast or a buoy, see
:doc:`../download`) reduced to a few hundred states with the maximum
dissimilarity algorithm
(:func:`~environmentaltools.temporal.maximum_dissimilarity_algorithm`).

**The output points.** A csv with ``name, x, y`` in the coordinates of the
grids: buoys, gauges, the points where you need the series.

In the synthetic example (end of step 3), this step is ``make_inputs.py``: it
writes in ``inputs/`` the bathymetry, the sea states and the points of a
synthetic beach, as your own scripts would write those of your site.

:Check: each input meets its checklist. The grids, the bathymetry and the
   points are checked again, in practice, by the figure and the table of
   step 6.


Step 5. Create your project and describe the grids
--------------------------------------------------

:You need: the grids and the bathymetry of step 4.
:You get: the section ``grids`` of ``swan.yaml`` filled for your coast.

Create the project and put your files in ``inputs/`` (replace the ones of the
idealised beach):

.. code-block:: bash

   python -m environmentaltools.models.swan new my_coast
   cp bathymetry.xyz states.csv points.csv my_coast/inputs/
   cp outer.grd outer.dep inner.grd inner.dep my_coast/inputs/     # curvilinear grids, if any

In ``my_coast/swan.yaml``, set ``project`` (the name SWAN writes in its files,
up to 16 characters) and replace the grids of the idealised beach with yours.
Each grid of ``grids:`` is one SWAN computation per case; a grid nested in
another one runs after it:

.. code-block:: yaml

   grids:
     outer:
       grd: inputs/outer.grd       # curvilinear (Delft3D/RGFGRID)
       dep: inputs/outer.dep       # depth at the nodes, positive downwards
     inner:
       regular: {xp: 13000, yp: 3000, alp: 0, dx: 50, dy: 50, nx: 81, ny: 101}
       bathymetry: {file: inputs/bathymetry.xyz, columns: [0, 1, 2], positive_down: true, method: linear}
       nested_in: outer

- **curvilinear**: ``grd`` and ``dep``; without ``dep``, ``bathymetry``
  interpolates the xyz points onto its nodes;
- **regular**: ``regular: {xp, yp, alp, dx, dy, nx, ny}`` (origin, rotation of
  the x axis in degrees counter-clockwise from East, spacing and number of
  nodes along x and y) and ``bathymetry``;
- **nesting**: ``nested_in: <parent>``. The nested grid is forced by the 2-D
  spectra of its parent on **every node of its perimeter**, in the order of
  Delft3D-WAVE: the parent writes them (``SPEC2D ABS``) and the nested grid
  reads them (``BOUN NEST … CLOSED``). Coordinates, bathymetry and nesting
  points are the same as those of Delft3D-WAVE for the same grids.

Dry nodes are written with ``set: depmin`` (0.05 m), as Delft3D-WAVE does. To
try settings before having the real grids, keep the idealised beach, or write
another one with :func:`planar_beach`.


Step 6. Check the grids and choose the boundaries
-------------------------------------------------

:You need: the section ``grids`` of step 5 (``boundaries`` can still be
   missing).
:You get: the section ``boundaries`` of the outer grid, and the figures of the
   grids to keep with the project.

Draw the grids and list the stretches of water along their sides:

.. code-block:: bash

   python -m environmentaltools.models.swan inspect my_coast/swan.yaml

The step ``inspect`` (:func:`inspect_grids`) writes in ``outputs/1_inspect/``
(``inspect_dir``):

- ``grids.png``: every grid (the depth of the first one, the outline of the
  others), each stretch of water along the sides of the grids that need
  boundaries, coloured by its mean depth and labelled with its side and its
  ``segment_ij``, and the points. Nested grids are only outlined: their parent
  forces them;
- ``grids_stretches.xlsx``: the same stretches in a table (also on the
  screen), with their nodes, depths and length.

**The open-sea boundary is usually the longest, deepest stretch**; short or
shallow ones are coast, harbours or river mouths.

Write it in the outer grid (a grid that is not nested needs ``boundaries``,
the stretches where the sea state of each case enters):

.. code-block:: yaml

   grids:
     outer:
       grd: inputs/outer.grd
       dep: inputs/outer.dep
       boundaries:
         - segment_ij: [81, 0, 81, 192]     # copied from the table of stretches

- ``side: S``: a whole side of the grid (``N``, ``NW``, ``W``, ``SW``, ``S``,
  ``SE``, ``E``, ``NE``): SWAN's ``BOUN SIDE``, the side whose outward normal
  is closest to that direction. For regular grids only: SWAN warns against it
  in curvilinear grids (``keyword SIDE should not be used for curvilinear
  grid``), use ``segment_ij`` there;
- ``segment_ij: [i1, j1, i2, j2]``: from one node to another;
- ``segment_xy: [[x1, y1], [x2, y2], …]``: through points;
- with ``variable:``, the sea state changes along the stretch:
  ``[{s: 0, hs: 0.78, dir: 19}, {s: 36747, hs: 1.0}]`` (``s`` = distance in m
  from its first point; ``hs`` and ``tp`` are factors on the state; ``dir`` an
  offset in degrees). :func:`boundary_distances` gives the distances of a
  ``segment_ij``.

**Lateral sides.** A side that is not forced lets no energy in: its shadow, a
wedge of the wave direction ± ~30° from where the boundary meets the coast,
spreads into the grid. Force every open-sea side, or make the outer grid wide
enough for the shadow to stay away from the nested grids and the points (the
idealised beach does the latter).

:Check: run ``inspect`` again: with the boundaries written it also draws
   ``grids_boundaries.png`` (:func:`plot_grids`: the grids, the forced
   boundaries in red and the points). The forced stretches are the open sea,
   every point is inside the grid where you want it, and the lateral shadows
   stay away from the points. No ``Warning: grid '…': … nodes are outside the
   bathymetry points`` on the screen (step 4).


Step 7. Set the physics and the outputs
---------------------------------------

:You need: the grids of steps 5 and 6.
:You get: the rest of block 1 of ``swan.yaml``, the same in every case.

**Physics and numerics.** ``physics:`` and ``numerics:`` are **named SWAN
commands**, written in the command file verbatim and in this order. The names
only serve to change or remove one in a variant (step 8), so any other SWAN
command can be added. The template has the stationary set-up of SWAN 41.51
validated against Delft3D-WAVE 4.07:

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

``spectral_grid`` (36 directions, 25 frequencies from 0.05 to 1 Hz; ``fmin``
well below the peak frequency of the longest swell), ``set`` (level, North
direction, ``depmin``, gravity, density) and ``boundary_spectrum`` (JONSWAP
γ = 3.3, peak period, directional spreading as a power of cos, 4) complete the
model. Which ones to calibrate: `Annex C. Key parameters and calibration`_.

**What each grid writes** (``outputs:``):

- ``points``: the csv of step 4. Every grid that contains a point writes it
  (``points_<grid>.tab``) with the quantities of ``point_quantities``
  (default: ``XP, YP, DEPTH, HSIGN, TPS, DIR, DSPR, WIND``); with
  ``point_spectra: true`` also their 2-D spectra (``spec_<grid>.sp2``).
- ``maps``: per grid, the quantities on every node (or a ``subgrid: [ix1,
  ix2, iy1, iy2]``) in ``map_<grid>.tab``. ``store: archive`` keeps a heavy
  map only in ``archive_dir`` of the computing machine (step 10).
- ``figures: {quantity: hs, dpi: 120, n_arrows: 20}``: a PNG of the maps of
  every case, drawn by ``run`` on the computing machine and copied with the
  results (useful when the maps stay archived).


Step 8. Define the cases
------------------------

:You need: the model of steps 5 to 7 and the sea states of step 4.
:You get: block 2 of ``swan.yaml``: the cases are every sea state × every
   active variant.

**Sea states.** Point block 2 to your table and map its columns:

.. code-block:: yaml

   states:
     file: inputs/states.csv      # csv or Excel (sheet: for a sheet)
     id: id                       # column with the name of each state (and of its folder)
     time: null                   # column with the date of each state, when they are instants of a series
     columns: {Hs: Hs, Tp: Tp, Dir: DirM, Vv: Vv, DirV: DirV, spreading: null, level: null}
     min_wind: 0.01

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

**States with a date** (``time``: the column of dates, in any format pandas
reads): every state is an instant of a series, so the results at the points
form a time series (``extract/points.xlsx`` and :func:`read_points` have a column
``time``). Without ``id`` the states are named after their date
(``20210110T0300``), and the case folders sort in time. Use it to run every
hour of a short series (a storm) as it is.

Other columns (a weight, a note…) are allowed and ignored.

**Variants** (optional): changes of the model run with every state, to
calibrate or for a sensitivity analysis. Best in a table (``variants_file``,
:func:`read_variants_table`): column ``variant`` and one column per changed key
written with dots; **an empty cell means "as in the project file"** and ``off``
removes a command:

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - variant
     - description
     - physics.wcap
   * - base
     - validated set-up
     -
   * - komen1
     - as Delft3D-WAVE 4.07
     - WCAP KOMEN delta=1

Any key of block 1 except the grids can change (``boundary_spectrum.spreading_value``,
``numerics.accur``…); the grids cannot (that is another project). Variants can
also go under ``variants:`` in ``swan.yaml``. ``active_variants`` chooses
which ones are prepared and run (all by default).

The cases are every state × every active variant, one folder per variant:
``<variant>/<state>`` (without variants, just ``<state>``). Switching a
variant on or off leaves the cases of the others as they are.

:Check: the ids are unique and the columns of ``states: columns`` exist in
   your table.


Step 9. Prepare the cases and review them
-----------------------------------------

:You need: steps 5 to 8.
:You get: one folder per case in ``outputs/2_prepare/`` (what SWAN reads),
   ``outputs/2_prepare/cases_overview.xlsx`` and ``outputs/2_prepare/states.png``.

.. code-block:: bash

   python -m environmentaltools.models.swan prepare my_coast/swan.yaml

The step ``prepare`` (:func:`prepare`) builds every case in memory and compares
it with the one on disk: new and changed cases are written (their result
becomes pending), the rest are kept. It writes:

- ``outputs/2_prepare/_common/``: the grid and bottom files, the nesting points and the
  output points, shared by every case;
- ``outputs/2_prepare/<case>/``: one command file per grid (``INPUT_<k>_<grid>``, in the
  order they run) and ``case.json`` (state, variant, stages);
- ``outputs/2_prepare/cases.csv``: one row per case with its state, variant and status;
- ``outputs/2_prepare/cases_overview.xlsx`` (:func:`write_overview`);
- ``outputs/2_prepare/states.png`` (:func:`plot_states`): the sea states as SWAN will
  read them: Hs against Tp, and the directions (coming from) with Hs and
  with the wind speed.

:Check: **before running**, ``states.png``: the states where you expect them
   (a table in another convention of direction, or with its columns swapped,
   shows up here: SWAN computes with whatever it is given). Then
   ``cases_overview.xlsx``: the sheet ``cases`` (every
   case with its sea state, as read from your table and as written), the sheet
   ``variants`` (every value a variant can change, base and variants side by
   side, in orange what a variant changes) and the sheet ``grids`` (grids in
   computation order, nodes, parent). Open one command file
   (``outputs/2_prepare/<case>/INPUT_1_<grid>``): the boundary, the wind and the physics
   are written in SWAN's language, as SWAN will read them (Annex A).


Step 10. Run the cases
----------------------

:You need: the cases of step 9 and SWAN (step 2).
:You get: ``outputs/3_run/<case>/``: the tables and maps of each grid, SWAN's
   reports and ``done.json``; ``outputs/3_run/run_log.csv``.

.. code-block:: bash

   python -m environmentaltools.models.swan run my_coast/swan.yaml --threads 4
   python -m environmentaltools.models.swan run my_coast/swan.yaml --case storm         # only some cases
   python -m environmentaltools.models.swan run my_coast/swan.yaml --variant komen1     # only a variant
   python -m environmentaltools.models.swan run my_coast/swan.yaml --filter storm       # names with this text
   python -m environmentaltools.models.swan run my_coast/swan.yaml --again              # repeat finished ones

The step ``run`` (:func:`run`) runs the cases without ``done.json`` of the
active variants, one after the other. For each case it copies the case and the
``_common`` files to a local folder (``run_dir``), runs every grid in order
and copies the outputs to ``outputs/3_run/<case>``. A case is finished when every
grid wrote its outputs; if the **first** case fails, the batch stops (the
other cases would fail the same way). Interrupted? Run it again: it goes on
where it stopped.

In block 3 of ``swan.yaml``:

- ``executable``, ``search_dirs``: see step 2;
- ``threads``: OpenMP threads (all cores by default; ``--threads`` overrides
  it);
- ``timeout_hours``: limit per grid and case;
- ``run_dir``: the local folder where SWAN runs (by default ``_run`` in
  ``results_dir``, removed when its cases finish); ``temp``: a folder of the
  system temporary folder, local in any computer (set it when ``results_dir``
  is synced, as ``work_dir: true`` of BARRIER). ``run_dir`` on a local disk and ``results_dir`` on a
  network or synced folder is the usual set-up: SWAN computes locally and only
  what is useful is copied;
- ``keep_run_dir: true``: keep the local run folder of finished cases (it is
  deleted by default; a failed case keeps it, to look at it);
- ``archive_dir``: where the maps with ``store: archive`` stay.

:Check: ``[1/3] calm: OK (outer 0.02 min, inner 0.05 min)`` on the screen for
   every case, followed by what to look at when there is something: the grids
   that did not converge and the errors and warnings of SWAN
   (``– inner: not converged (96.2 % < 97 %), 1 SWAN warning``), summed up at
   the end of the run (`Annex D. Common problems`_). The column ``result`` of
   ``cases_overview.xlsx`` (written again by ``run``) says which cases are
   ``done`` and which are still ``pending``. A
   failed case: open ``PRINT_<grid>`` and ``Errfile_<grid>`` in
   ``outputs/3_run/<case>`` first, then `Annex D. Common problems`_. The outputs are
   described in `Annex B. The outputs`_.


Step 11. Analyse the results
----------------------------

:You need: the results of step 10.
:You get: in ``outputs/4_postprocess/``: ``convergence.xlsx`` and one folder per mode
   with a section in block 4: ``extract/`` (``points.xlsx`` and the maps of
   the cases you choose), ``compare/`` (variants against a reference) and
   ``observations/`` (the model against buoys).

Block 4 of ``swan.yaml`` has one section per mode; a mode without its section
is not done:

.. code-block:: yaml

   extract:                  # the results of every case
     # grids: null           # grids of points.xlsx (null: all of them)
     # format: xlsx          # or csv, for thousands of cases
     maps:
       cases: [storm]        # a state without variant stands for that state in every active variant
       quantity: null        # hs, tps, dir… (null → the first saved quantity)

   compare:                  # variants against a reference
     reference: base         # every active variant against this one
     # pairs: [[komen1, base]]
     # quantities: [hs, tps, dir]
     # maps: {cases: [storm], quantity: hs}   # maps of the difference

   observations:             # the model against observations (to calibrate)
     file: inputs/buoys.csv          # time and one column per station
     stations: inputs/stations.csv   # name, variable (hs, tps, dir…), point (an output point)
     # start: null, end: null        # comparison period
     # max_lag_minutes: 30           # an observation within this time of a model instant
     # model_series: null            # null: the cases with a date; or a series made outside

.. code-block:: bash

   python -m environmentaltools.models.swan postprocess my_coast/swan.yaml

The step ``postprocess`` (:func:`postprocess`) only does what is pending: a
mode again when there are new results or its section or ``outputs`` changed,
a map when its cases were run again (``--again``: all of them anyway). Other
changes of ``swan.yaml`` leave them as they are. It writes:

- ``convergence.xlsx`` (always): one row per case and grid with the accuracy
  reached, the iterations, the errors and warnings of ``PRINT`` and the
  minutes (:func:`summary`);
- ``extract/points.xlsx``: every finished case × grid × point, with the
  output quantities, the sea state of the case and its date when the states
  have one (:func:`read_points`);
- ``extract/maps/<case>.png``: the maps of the cases of ``maps: cases``
  (:func:`plot_case_maps`; :func:`map_cases` lists them), on the coordinates
  of the grid, land and dry nodes blank;
- ``compare/<a>_vs_<b>.xlsx``: every active variant ``a`` against the
  reference ``b`` (and the ``pairs``, :func:`compare_pairs`), sea state by
  sea state and point by point, on the finest grid of each point: the sheet
  ``summary`` (per point and quantity: the largest difference and its state,
  the mean and the largest relative difference) and the sheet ``cases``
  (:func:`compare_variants`);
- ``compare/<a>_vs_<b>.png``: ``a`` against ``b``, one panel per quantity, a
  marker per state and point and the 1:1 line (:func:`plot_compare`): a change
  that only matters in some states (storms, a direction) shows up there;
- ``compare/maps/<a>_vs_<b>_<state>.png``: maps of ``a − b`` for the states
  of ``compare: maps`` (:func:`plot_compare_maps`);
- ``observations/observations.xlsx``: the model against the observations,
  station by station and variant by variant (:func:`compare_observations`):
  sheet ``summary`` (the variants side by side: pairs, bias, RMSE, scatter
  index, correlation; :func:`~environmentaltools.temporal.error_metrics`),
  ``metrics`` and ``pairs``; ``observations/<variant>.png``: one row per
  station, the observed series with the model on it, and model against
  observed.

The two tables of ``observations`` are those of the same mode of BARRIER:
``file`` with the time (first column) and one column per station, and
``stations`` with one row per station: ``name`` (its column in ``file``),
``variable`` (a column of ``points.xlsx``: ``hs``, ``tps``, ``dir``…) and
``point`` (an output point, step 4). The model series at the points
(:func:`model_series`) comes from the **cases with a date** (``states:
time``, step 8: every state is an instant), each point on the finest grid
where it has a result; each model instant takes the closest observation within
``max_lag_minutes``. With **representative states** (a selection of a long
series) the cases have no date: rebuild the series at the points outside the
workflow, from ``extract/points.xlsx``
(:func:`~environmentaltools.temporal.reconstruction`), write it as a table
like ``points.xlsx`` (``time``, ``point`` and the quantities) and give it as
``model_series``: the comparison is then the same.

:Check: **first** ``convergence.xlsx``: every grid ``converged`` with
   ``errors`` 0 (calm states, Hs ~0.2 m, often use up the iterations without
   reaching the required percentage; their results are usually fine). Then
   ``extract/points.xlsx`` and the maps: the waves turn towards the coast and
   break in shallow water. In ``compare/``, the summary first: which points
   and states a variant changes, and by how much. In ``observations/``, the
   figure before the numbers: a lag, a wrong station or a wrong unit show up
   there.

**Anything else, from Python.** :func:`read_points` gives every case × grid ×
point with its sea state, e.g. to look at the results by direction sectors::

    cfg = swan.load_config("my_coast/swan.yaml")
    points = swan.read_points(cfg)                       # long table: case, grid, point, hs, tps, dir…
    hs = points[points.grid == "inner"].pivot_table(index="case", columns="point", values="hs")
    conv = swan.summary(cfg)
    m = swan.read_map(cfg, "storm", "inner")             # one row per node
    spec = swan.read_spectra_case(cfg, "storm", "inner") # 2-D spectra at the points
    swan.spectrum_parameters(spec)                       # Hs, Tp and mean direction of each spectrum

    swan.plot_map(cfg, "storm", "inner", "hs")           # one map with direction arrows
    swan.plot_case_maps(cfg, "storm", file_name="storm.png")   # every map of a case
    swan.plot_wave_field(cfg, "storm", "inner", fname="storm_publication.png")

:func:`plot_wave_field` draws the same publication figure as
:func:`~environmentaltools.models.delft3d.plot_wave_field` (cartopy basemap,
coastline, arrows scaled by the field), so Delft3D and SWAN figures can be put
side by side.


Step 12. Change something and run again
---------------------------------------

Every step only does what is pending, so you can change anything and run the
same steps again (or ``all``, which runs the three in a row):

.. code-block:: bash

   python -m environmentaltools.models.swan all my_coast/swan.yaml

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - You change
     - What is redone
   * - the grids, the bathymetry or the points
     - every case (prepare, run, postprocess)
   * - the rest of block 1 (physics, numerics, spectra, outputs…)
     - every case
   * - a row of the sea states table
     - the cases of that state, in every active variant
   * - a row of the variants table
     - the cases of that variant
   * - a new row (state or variant)
     - the new cases only
   * - ``active_variants``
     - the cases of the variant switched on; the others are kept
   * - block 4 (the maps)
     - the map figures, without running

``prepare`` prints how many cases it created, updated and kept (and why every
case is written again, when the grids or points changed). ``run --again`` and
``postprocess --again`` redo their step anyway.


Annex A. SWAN files
-------------------

A **case** is a folder with one command file per grid, ``INPUT_<k>_<grid>``,
plus the files of ``outputs/2_prepare/_common/``. The workflow writes them all; this annex
is for reading them. SWAN reads its commands from a file called ``INPUT`` in
the folder it runs in: :func:`run` copies each command file there in turn.

A command file (the outer grid of the storm of the idealised beach)::

    PROJECT 'ideal_beach' '3'
      'storm'
      'grid outer'
    SET LEVEL=0.00 NOR=90.00 DEPMIN=0.05 MAXMES=1000 MAXERR=2 GRAV=9.81 RHO=1025.0 INRHOG=1 NAUTICAL
    MODE STATIONARY TWODIMENSIONAL
    CGRID REGULAR 0 0 0 30000 8000 120 32 CIRCLE 36 0.05 1.0 24
    INPGRID BOTTOM REGULAR 0 0 0 120 32 250 250
    READINP BOTTOM 1.0 'bottom_outer.txt' 4 0 FREE
    WIND 15.00 170.00
    BOUN SHAPE JONSWAP 3.30 PEAK DSPR POWER
    BOUN SIDE S CCW CONSTANT PAR 4.00 12.00 165.00 4.00
    GEN3 KOMEN DRAG WU
    ...
    POINTS 'NEST1' FILE 'nest_inner.pts'
    SPEC 'NEST1' SPEC2D ABS 'nest_inner.sp2'
    POINTS 'PTS' FILE 'points.pts'
    TABLE 'PTS' HEAD 'points_outer.tab' XP YP DEPTH HSIGN TPS DIR DSPR WIND
    COMPUTE
    STOP

The nested grid reads the spectra of its parent (``BOUN NEST 'nest_inner.sp2'
CLOSED``) instead of ``BOUN SHAPE``/``BOUN SIDE``. In ``_common/``:
``bottom_<grid>.txt`` (depth at the nodes), the ``.grd`` of curvilinear grids,
``nest_<grid>.pts`` (nesting points), ``points.pts`` and ``points.csv``.


Annex B. The outputs
--------------------

In ``outputs/3_run/<case>/``:

- ``points_<grid>.tab``, ``map_<grid>.tab``, ``spec_<grid>.sp2``: the tables
  and spectra of step 7;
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
the module do (:func:`read_map`).


Annex C. Key parameters and calibration
---------------------------------------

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
states table) and then on all of them, and compared with the measurements
in the mode ``observations`` (step 11): its sheet ``summary`` puts the
variants side by side.


Annex D. Common problems
------------------------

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
``outputs/3_run/<case>`` (the run folder is also kept). Typical causes: a named
command of ``physics``/``numerics`` that this SWAN version does not accept (they
are written verbatim), or 0 m/s of wind with SWAN 41.51 because the wind columns
are not where ``states: columns`` says (the module raises the speeds it reads to
``min_wind``).

**Error 0xC0000139 on Windows**: SWAN found the DLLs of the Delft3D GUI. The
module only adds the DLL folders of the computational kernel; check that
``SWAN_EXE`` or ``executable`` point to the kernel executable.

**"Warning: SWAN messages in … cases" at the end of** ``run``: SWAN wrote
warnings or errors in ``PRINT``. With ``MAXERR=2`` (Annex G) it computes in
spite of errors of level 2, so the case is ``OK`` but its results may be wrong:
read each message in ``PRINT_<grid>`` (the column ``messages`` of
``convergence.xlsx`` lists them). The usual one, ``Differences in wave height
at the boundary`` on a nested grid, lists the boundary nodes where the wave
height computed differs from the one received from the parent by 10 % or more:
harmless in a few nodes with small waves next to the coast (as in the
idealised beach), a sign of a wrong nesting when they are many or in deep
water (the parent grid too short, or its side not forced there).

**Calm states do not converge** (``converged`` false in ``convergence.xlsx``):
the 50 iterations of ``NUM ACCUR`` are used up before 97 % of the nodes meet
the criteria. Their results are usually fine; raise the iterations in a variant
if needed.

**A shadow along a side of the grid**: that side is not forced (step 6). Force
it, or widen the outer grid.

**"Warning: grid '…': … nodes are outside the bathymetry points"**, or a
strange bottom near the edge of a grid: the grid reaches beyond the bathymetry
points, and those nodes took the depth of the nearest point (step 4). Extend
the bathymetry or shrink the grid.

**Land looks like very shallow water with Hs ≈ 0 in the outputs**: dry nodes
are written with ``depmin``, and with ``SETUP`` SWAN gives them a small depth.
The figures take land from the input bathymetry.

**Directions turned by 90° or 180°**: the tables of the module are nautical
(``SET NAUTICAL``). Outputs of Delft3D-WAVE extracted from NetCDF can be
Cartesian; do not convert SWAN outputs again.

**Every case is written and run again**: block 1 changed (the grids, the
bathymetry, the points, the physics…); ``prepare`` prints why. A changed row
only redoes its cases.

**Reading the results stops for minutes on a synced folder** (Synology Drive,
OneDrive with files on demand): the files are not on the computer. Make them
available offline before reading many cases.


Annex E. Coupling
-----------------

The module is not coupled online with other models of the repository. The
links are through tables:

- **Upstream of SWAN (sea states).** Offshore series from a hindcast or a buoy
  (:doc:`environmentaltools.download <../download>`: ERA5, Copernicus Marine),
  reduced to the cases with
  :func:`~environmentaltools.temporal.maximum_dissimilarity_algorithm`.
- **Downstream of SWAN (series at the coast).** ``extract/points.xlsx`` gives the
  propagated state of every case at every point; the whole series at a point is
  rebuilt from the cases with radial basis functions
  (:func:`~environmentaltools.temporal.reconstruction`), outside the workflow;
  given back as ``model_series``, the mode ``observations`` compares it with
  the buoys (step 11). The series feed the statistics of
  :doc:`environmentaltools.temporal <../temporal>`.
- **Currents and sediment transport.** ``environmentaltools.models.swan_copla``
  is a separate workflow (SWAN → COPLA → Kobayashi transport) on regular grids;
  cross-shore profiles during storms are better solved with CSHORE (see
  :doc:`../models`).
- **Delft3D-WAVE.** Same grids, nesting and figures, so a Delft3D-WAVE project
  can be run with SWAN directly (with every SWAN option available, e.g. the
  whitecapping ``delta``) and compared.


Annex F. The workflow from Python
---------------------------------

Every step is a function; the project file is the same::

    from environmentaltools.models import swan

    swan.new_project("my_coast")                       # step 5
    cfg = swan.load_config("my_coast/swan.yaml")       # optional overrides: load_config(file, {"threads": 2})
    swan.inspect_grids(cfg, file_name="grids.png")     # step 6 (inspect); swan.plot_grids(cfg) with boundaries
    swan.prepare(cfg)                                  # step 9 (prepare)
    swan.run(cfg)                                      # step 10 (run); run(cfg, variants=["komen1"]) for some
    swan.postprocess(cfg)                              # step 11 (postprocess)

**Minimal example.** The project of ``new`` (step 3) from Python: a straight
beach with a constant slope, an outer grid of 30 × 8 km (250 m) forced along
its offshore side, a grid of 4 × 5 km (50 m) nested in it, three sea states and
four points along a cross-shore profile at 20, 10, 5 and 2 m depth. It runs the
whole workflow in about half a minute:

.. literalinclude:: swan_files/minimal_example.py
   :language: python

Expected result: every grid of every case converges, without errors (the
last table: ``converged`` true, ``errors`` 0); the first two tables give Hs
(m) and the mean direction (°) at the points on the nested grid. The states
are calm (Hs 1 m, Tp 7 s, from 180°, no wind), moderate (2.5 m, 10 s, 200°,
wind 10 m/s) and storm (4 m, 12 s, 165°, wind 15 m/s).

**Validation of the module.** The tests (``tests/test_models_swan.py``) do not
need SWAN: they check the grids and their perimeter, the command files, the
creation and update of cases and variants, the readers, the postprocessing, the
figures and the command line (the run is replaced by a fake executable). The
module was also validated against Delft3D-WAVE 4.07 (its SWAN 41.51) with the
nested curvilinear grids of a real coast (Zonation and bias article, 2026):
the grid coordinates, bathymetry and nesting points are identical to those of
Delft3D-WAVE, and the results at the points agree within ±0.4 %.


Annex G. Every option of swan.yaml
----------------------------------

Every key of ``swan.yaml`` that becomes a SWAN command: the command the
workflow writes (with the value of the project template), what SWAN 41.51 does
without it, and notes. The defaults of SWAN are taken from its source code
(``swanmain.ftn``, ``swanpre1.ftn``, ``swanpre2.ftn``); what happens when a
command is removed or changed was checked with runs of the idealised beach of
step 3 (three states, a variant per change). The keys of the workflow itself
(folders, executable, threads…) are explained in the project template.

``physics`` and ``numerics`` are written **verbatim and in order**: any other
SWAN command goes there as one more entry (``triad: TRIAD``,
``diffraction: DIFFRAC``, ``no_breaking: OFF BREAKING``…), in the project file
or as a column of the variants table. ``off`` in the variants table (or
``null`` in the project file) removes a command, and then SWAN uses **its own
default**, which is not always "switched off": see ``physics.breaking``.

**set** (``SET``)

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Key
     - Written
     - Without it (SWAN)
     - Notes
   * - ``level``
     - ``LEVEL=0.00``
     - 0
     - Water level added to the depths (m). A ``level`` column of the states
       table overrides it for each state.
   * - ``nor``
     - ``NOR=90.00``
     - 90
     - Direction of North in the grid (° from the x axis): 90 when y points
       North.
   * - ``depmin``
     - ``DEPMIN=0.05``
     - 0.05
     - Minimum depth (m): shallower nodes are dry. The workflow also writes
       it as the depth of dry nodes in ``bottom_<grid>.txt``.
   * - ``maxmes``
     - ``MAXMES=1000``
     - 200
     - Maximum number of messages in ``PRINT``.
   * - ``maxerr``
     - ``MAXERR=2``
     - 1
     - Highest level of message with which SWAN still computes (1 warnings,
       2 errors that SWAN can repair, 3 severe). With 2, as Delft3D-WAVE,
       SWAN runs **in spite of** errors of level 2: read ``PRINT`` (step 11).
   * - ``grav``, ``rho``
     - ``GRAV=9.81 RHO=1025.0``
     - 9.81, 1025
     - Gravity (m/s²) and water density (kg/m³).
   * - ``inrhog``
     - ``INRHOG=1``
     - 0
     - 1: spectra written as energy (J/m²/Hz/°); 0: as variance (m²/Hz/°).
       :func:`read_spectra` converts both to variance. Hs and the other
       integrated quantities do not change.
   * - ``convention``
     - ``NAUTICAL``
     - ``CARTESIAN``
     - Directions of input and output: nautical (coming from, clockwise from
       North) or Cartesian (going to, counter-clockwise from the x axis).
       The states table and the figures assume ``NAUTICAL``.

**spectral_grid** (``CGRID … CIRCLE``)

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Key
     - Written
     - Without it (SWAN)
     - Notes
   * - ``ndir``
     - ``CIRCLE 36``
     - required
     - Directions on the full circle: 36 gives 10°.
   * - ``fmin``, ``fmax``
     - ``0.05 1.0``
     - required
     - Frequency range (Hz). ``fmin`` well below the peak frequency of the
       longest swell (0.05 Hz: periods up to 20 s).
   * - ``msc``
     - ``24``
     - required
     - Frequency intervals (``msc + 1`` frequencies, logarithmic).

**grids** (``CGRID``, ``INPGRID``, ``READINP``, ``READGRID``, ``BOUN``)

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Key
     - Written
     - Notes
   * - ``regular``
     - ``CGRID REGULAR``, ``INPGRID BOTTOM REGULAR``
     - Origin, rotation, spacing and nodes; the bathymetry on the same nodes.
   * - ``grd`` (+ ``dep``)
     - ``CGRID CURVILINEAR``, ``READGRID COORDINATES``, ``INPGRID BOTTOM
       CURVILINEAR``
     - A curvilinear grid of Delft3D/RGFGRID, written as Delft3D-WAVE does;
       inactive nodes as exception values. ``COORDINATES SPHERICAL`` when the
       ``.grd`` is in longitude and latitude.
   * - ``bathymetry``
     - ``READINP BOTTOM 1.0 'bottom_<grid>.txt'``
     - xyz points interpolated onto the nodes (positive downwards), when the
       grid has no ``dep``. Nodes outside the points take the depth of the
       nearest one, with a warning (step 6).
   * - ``boundaries``
     - ``BOUN SIDE … CCW`` / ``BOUN SEGMENT IJ`` / ``BOUN SEGMENT XY`` +
       ``CONSTANT PAR`` (or ``VARIABLE PAR`` with ``variable``)
     - Only for grids not nested; SWAN's own default is no incoming waves.
       ``side`` should not be used on curvilinear grids (SWAN warns): use
       ``segment_ij``. A side left without waves casts a shadow (Annex D).
   * - ``nested_in``
     - ``BOUN NEST 'nest_<grid>.sp2' CLOSED`` (and, in the parent,
       ``POINTS 'NESTk'`` + ``SPEC 'NESTk' SPEC2D ABS``)
     - The parent writes the 2-D spectra along the whole perimeter of the
       child, as Delft3D-WAVE.

**boundary_spectrum and states** (``BOUN SHAPE``, ``BOUN … PAR``, ``WIND``)

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Key
     - Written
     - Without it (SWAN)
     - Notes
   * - ``boundary_spectrum.shape``, ``gamma``
     - ``BOUN SHAPE JONSWAP 3.30``
     - JONSWAP, γ = 3.3
     - Also ``PM``, ``GAUSS`` (width 0.01 Hz) and ``BIN``. ``TMA`` needs a
       depth the workflow does not write: not supported.
   * - ``period``
     - ``PEAK``
     - ``PEAK``
     - ``Tp`` of the states is the peak period; ``MEAN`` for a mean period.
   * - ``spreading``, ``spreading_value``
     - ``DSPR POWER`` + 4.00 in ``PAR``
     - ``POWER``
     - Directional spreading as the power m of cos^m (4: a spreading of 25°; 2: 31.5°; 10: 17°), or
       ``DEGREES`` and the spreading in degrees. A ``spreading`` column of
       the states table overrides the value for each state.
   * - states ``Hs``, ``Tp``, ``Dir``
     - ``PAR <Hs> <Tp> <Dir> <spreading>``
     - —
     - Nautical direction (coming from).
   * - states ``Vv``, ``DirV``
     - ``WIND <Vv> <DirV>``
     - no wind
     - Without a ``Vv`` column there is no wind. Speeds below
       ``states.min_wind`` (0.01 m/s) are raised to it: SWAN 41.51 stops
       with quadruplets and no wind.
   * - states ``level``
     - ``SET LEVEL=``
     - ``set.level``
     - Water level of each state (tide, surge).

**physics** (verbatim, in order)

.. list-table::
   :header-rows: 1
   :widths: 20 22 23 35

   * - Key
     - Written
     - Without it (SWAN 41.51)
     - Notes (runs of the idealised beach)
   * - ``gen3``
     - ``GEN3 KOMEN DRAG WU``
     - Third generation, **Westhuysen** (wind input of Yan, whitecapping of
       Alves and Banner), quadruplets on
     - Removed, the wind input is Westhuysen's and the whitecapping that of
       ``wcap``: Hs changed by up to 7 cm. Removing ``gen3`` and ``wcap``
       (SWAN's default physics) gave Hs within 1.5 cm of the module's.
   * - ``wcap``
     - ``WCAP KOMEN delta=0``
     - Komen with ``delta=1`` after ``GEN3 KOMEN``; Westhuysen without
       ``GEN3``
     - The set-up of the module (Komen, ``delta=0``) is the one validated
       against Delft3D-WAVE. Removed (so ``delta=1``): Hs up to 10 cm lower
       offshore.
   * - ``breaking``
     - ``BREAK CON 1.00 0.73``
     - **On**, α = 1.0, γ = 0.73
     - Removing it **does not switch breaking off** (same results as the
       base, bit for bit): to switch it off, ``OFF BREAKING`` (Hs at 2 m
       depth went from 1.2 to 4.5 m in the storm). ``prepare`` warns when it
       is removed (:func:`check_config`).
   * - ``friction``
     - ``FRIC JON 0.067``
     - Off
     - Removed: no bottom friction (Hs up to 15 cm higher). ``FRIC JON``
       without a value takes 0.038 in SWAN 41.51 (0.067 in older versions,
       and in Delft3D-WAVE).
   * - ``limiter``
     - ``LIM 10 1``
     - Ursell 10, Qb 1
     - The same values as SWAN's default: removing it changes nothing.
   * - ``setup``
     - ``SETUP``
     - Off
     - Wave set-up added to the depth; removed, Hs a few cm lower in the
       surf zone. In the maps, land nodes may look wet with Hs ≈ 0 (Annex D).
   * - any other
     - verbatim
     - —
     - ``TRIAD``, ``DIFFRAC``, ``OFF QUAD``, ``OFF WCAP``, ``VEGETATION``…
       Triads are off by default in SWAN.

**numerics** (verbatim, in order)

.. list-table::
   :header-rows: 1
   :widths: 20 22 23 35

   * - Key
     - Written
     - Without it (SWAN 41.51)
     - Notes (runs of the idealised beach)
   * - ``dir``
     - ``NUM DIR cdd=0.50 SIGIM css=0.50``
     - cdd = 0.5, css = 0.5
     - SWAN's own values: removing it changes nothing.
   * - ``accur``
     - ``NUM ACCUR 0.02 0.02 0.02 97.0 50``
     - ``STOPC``: curvature criterion, 0.005 m, 1 %, 99.5 % of wet nodes,
       up to 50 iterations
     - ``ACCUR`` is the older and looser criterion used by Delft3D-WAVE
       (3–5 iterations in the idealised beach). Removed, SWAN's criterion
       took 7–10 iterations and changed Hs by up to 9 cm. ``NUM STOPC …``
       sets it explicitly.

**outputs** (``POINTS``, ``TABLE``, ``SPEC``, ``GROUP``)

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Key
     - Written
     - Notes
   * - ``points``
     - ``POINTS 'PTS' FILE 'points.pts'``
     - The same points in every grid (outside a grid, SWAN writes exception
       values).
   * - ``point_quantities``
     - ``TABLE 'PTS' HEAD 'points_<grid>.tab' …``
     - Any quantity of SWAN's ``TABLE`` (``HSIGN``, ``TPS``, ``TM01``,
       ``DIR``, ``DSPR``, ``WLEN``, ``SETUP``, ``FORCE``…), see Annex B.
   * - ``point_spectra``
     - ``SPEC 'PTS' SPEC2D ABS 'spec_<grid>.sp2'``
     - 2-D spectra at the points (:func:`read_spectra`).
   * - ``maps``
     - ``TABLE 'COMPGRID' NOHEAD 'map_<grid>.tab' …`` (``GROUP 'MAP'
       SUBGRID`` with ``subgrid``)
     - Quantities on every node of a grid; coordinates in the table keep only
       about 4 significant digits, so figures use those of the grid.

**Always written**: ``PROJECT`` (``project``, at most 16 characters, and the
run number), ``MODE STATIONARY TWODIMENSIONAL``, ``COMPUTE`` and ``STOP``.
``COMPUTE`` goes without ``STATIONARY``: a gfortran build takes
``STATIONARY`` for an unknown command and reports an error.

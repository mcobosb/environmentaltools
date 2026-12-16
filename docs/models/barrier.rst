BARRIER: user guide
===================

.. currentmodule:: environmentaltools.models.barrier

This page takes you from nothing to the results of BARRIER for your channel,
in twelve steps, in the order of the work: install the model, check that it
runs, prepare your data, build the model, define the cases, run them and
analyse them. Every step says what you need, what you do, what you get and how
to check it before going on. The annexes at the end hold the details: the
BARRIER files, the outputs, the parameters, the common problems. The reference
of every function is in :doc:`../models` (section *BARRIER*).

.. contents:: On this page
   :local:
   :depth: 1


What it does and limitations
----------------------------

BARRIER (https://github.com/mcobosb/Barrier, M. Cobos, GPL-3.0) is a 1-D
estuarine model written in C++. It solves the cross-section averaged
Saint-Venant equations (TVD MacCormack scheme, wetting and drying) coupled with
the transport of salinity and, optionally, temperature and sediment, along a
channel described by cross-section tables. The density gradient (baroclinic
term) can be included in the momentum equation.

Use it for tidal propagation and salt intrusion along an estuary or a tidal
river over weeks to years: tidal amplitude and phase along the channel,
discharge, salinity at intakes, effect of river discharge or of changes in the
channel (dredging, roughness).

Limitations:

- **1-D, cross-section averaged.** No lateral or vertical structure:
  stratification, secondary currents, lateral salinity gradients or flow over
  flood plains in plan are not resolved. Lateral storage is represented only by
  the storage factor ``Sf``.
- **One channel.** No networks or branches; tributaries enter as point
  discharges (lateral inflows).
- **Geometry from tables.** The channel is what ``cross-sections.csv`` and
  ``along_channel_data.csv`` say: one table of area, width and perimeter
  against the level per section, built from a DEM and a channel axis or for an
  idealised channel.
- **The section average hides processes** that need to be parameterised: salt
  intrusion depends on the longitudinal dispersion ``Kh``, which is a
  calibration parameter, not a result.

Conventions used everywhere in the module:

- ``x`` (m) grows from the **upstream boundary** (``x = 0``, first section) to
  the **mouth** (last section, downstream boundary).
- ``km`` is the distance to the mouth, ``(x_max − x) / 1000``: ``km 0`` is the
  mouth. Points, stations and figures use ``km``.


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
     - `Step 1. Compile BARRIER`_
     - CMake, once per computer
     - ``build/barrier`` exists
   * - 2
     - `Step 2. Install environmentaltools and point it to BARRIER`_
     - ``pip``; ``BARRIER_EXE``
     - ``--help`` answers
   * - 3
     - `Step 3. Check the installation with the idealised channel`_
     - ``new`` + ``all``
     - both cases ``done``, figures as described
   * - 4
     - `Step 4. Prepare your data`_ (outside the workflow)
     - your own tools
     - the checklist of each input
   * - 5
     - `Step 5. Create your project and describe the channel`_
     - ``new``; section ``geometry`` of ``barrier.yaml``
     - —
   * - 6
     - `Step 6. Build the geometry and check it`_
     - ``base``
     - ``geometry.png``, ``geometry_report.xlsx``
   * - 7
     - `Step 7. Set the parameters and the simulation`_
     - sections ``parameters`` and ``simulation``; ``base``
     - ``parameters.png``, ``outputs/1_base/base_case/config.yaml``, the warnings
   * - 8
     - `Step 8. Define the cases`_
     - edit ``cases.xlsx``
     - one row per case
   * - 9
     - `Step 9. Prepare the cases and review them`_
     - ``prepare``
     - ``cases_overview.xlsx``, ``section_parameters.png``
   * - 10
     - `Step 10. Run the cases`_
     - ``run``
     - ``OK`` per case; ``barrier_console.txt`` if not
   * - 11
     - `Step 11. Analyse the results`_
     - block 4 of ``barrier.yaml``; ``postprocess``
     - ``extract/``, ``compare/``, ``observations/``
   * - 12
     - `Step 12. Change something and run again`_
     - the same steps, or ``all``
     - only what changed is redone

Every command of the steps is ``python -m environmentaltools.models.barrier
<step> barrier.yaml``; the same steps are functions for Python (see
`Annex F. The workflow from Python`_). Run it from any folder: the paths of
``barrier.yaml`` are relative to the file itself. The options:

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Command
     - Options
     - What they do
   * - ``new <folder>``
     - —
     - Creates ``<folder>/barrier.yaml``, ``cases.xlsx`` and ``inputs/``.
   * - ``base barrier.yaml``
     - ``--again``
     - Writes the whole base case again, changed or not.
   * - ``prepare barrier.yaml``
     - —
     - Creates or updates the folder of every case (``--case`` and
       ``--again`` are accepted and ignored).
   * - ``run barrier.yaml``
     - ``--case NAME``, ``--again``
     - ``--case``: only that case (repeat it for several:
       ``--case 001_a --case 002_b``). ``--again``: run also the cases that
       already have a result.
   * - ``postprocess barrier.yaml [mode]``
     - ``extract``, ``compare`` or ``observations``; ``--case NAME``, ``--again``
     - ``mode``: only that mode (without it, every mode with its section).
       ``--case``: only that case, or the pairs with it (repeatable; not for
       ``observations``). ``--again``: process again what is up to date.
   * - ``all barrier.yaml``
     - ``--case NAME``, ``--again``
     - The four steps in a row; ``--case`` and ``--again`` apply to ``run``
       and ``postprocess``.

``python -m environmentaltools.models.barrier --help`` prints the same.


Step 1. Compile BARRIER
-----------------------

:You need: conda (e.g. `Miniforge <https://github.com/conda-forge/miniforge>`_)
   and git; on Windows, WSL first (below). Nothing else: the compiler, CMake,
   ``netcdf``, ``yaml-cpp`` and OpenMP come in a conda environment of their
   own, the same on macOS and Linux/WSL, without administrator rights and
   without touching the system.
:You get: the executable ``build/barrier``.

**On Windows, everything goes in WSL** (Linux inside Windows). BARRIER is
compiled there as a Linux program, which the Python of Windows cannot launch,
so Python and every command of this guide run in WSL too. Once per computer:

1. Install WSL: in a PowerShell opened as administrator, ``wsl --install``
   (it installs Ubuntu). Restart, open *Ubuntu* from the Start menu and create
   your Linux user.
2. Install Miniforge inside Ubuntu (WSL does not see a conda installed in
   Windows)::

       wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
       bash Miniforge3-Linux-x86_64.sh -b
       ~/miniforge3/bin/conda init bash
       exec bash

3. Work in your Linux home (``~/``), not in the Windows disk (``/mnt/c/...``):
   compiling there is much slower, and a model writing its results in a
   synced folder (OneDrive, Synology) can leave them unreadable (see
   `Annex D. Common problems`_). To copy a folder from Windows:
   ``cp -r /mnt/c/Users/<you>/Downloads/<folder> ~/``. To see the figures and
   tables from Windows, ``explorer.exe .`` opens the current folder in the
   Windows Explorer.

From here on, the commands are the same as on Linux, in the Ubuntu terminal.

Create the build environment, once per computer::

    mamba create -n barrier-build -c conda-forge cmake make pkg-config cxx-compiler libnetcdf yaml-cpp llvm-openmp

Then clone and compile, with the environment active::

    conda activate barrier-build
    git clone https://github.com/mcobosb/Barrier.git
    cd Barrier
    # macOS
    cmake -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo
    # Linux / WSL
    cmake -B build
    cmake --build build -j 4
    conda deactivate
    # the executable is build/barrier

- **If you have the code in a folder** (e.g. from a zip) instead of the
  repository, skip ``git clone`` and ``cd`` into that folder (on WSL, a copy
  in your Linux home); the rest is the same.
- **On macOS, ``RelWithDebInfo``.** BARRIER's default build type
  (``ReleaseFast``, also ``Release``) passes options of the Linux linker
  (``-Wl,--gc-sections``, ``-Wl,--strip-all``) and fails on macOS with
  ``ld: unknown option: --gc-sections``. ``RelWithDebInfo`` is optimised as
  well (``-O3``, link-time optimisation).
- With ``conda activate``, CMake takes the compiler and the libraries of the
  environment, and the executable keeps the path to them: it runs later
  without activating the environment. Do not remove the environment.
- **Not with Homebrew** (macOS): Apple's compiler does not find Homebrew's
  ``libomp`` without extra options (BARRIER would run without OpenMP), and
  libraries from Homebrew and conda mixed in one build can link wrong
  versions.
- On Linux/WSL the system packages also work
  (``sudo apt-get install build-essential cmake pkg-config libnetcdf-dev
  libyaml-cpp-dev libomp-dev``, then the same ``cmake`` lines).
- To compile again after a ``git pull``: ``conda activate barrier-build``
  and ``cmake --build build -j 4``.

Use one build folder per computer: a binary built on WSL/Linux does not run on
macOS and vice versa (see `Annex D. Common problems`_, *Exec format error*).

Checked on macOS (Apple silicon) on 2026-12-09: a new environment, the
repository cloned from GitHub, ``RelWithDebInfo``: compiled in 8 s, with
OpenMP, and the project of step 3 runs. Checked on WSL (Ubuntu, Windows) on
2026-12-13: the code in a folder, compiled with OpenMP and the libraries of
the conda environment; environmentaltools from a ``.whl`` file, and the
project of step 3 and the synthetic example (steps 4 to 12) run.

:Check: ``build/barrier`` runs: with no arguments it prints its banner, the
   error ``No configuration file detected`` and its usage (``barrier
   <config_file>``).


Step 2. Install environmentaltools and point it to BARRIER
----------------------------------------------------------

:You need: Python ≥ 3.12 and the executable of step 1.
:You get: the module ``environmentaltools.models.barrier``, which finds
   BARRIER by itself.

Install the package in an environment of its own (see :doc:`../installation`);
the BARRIER module needs only the base dependencies::

    conda create -n environmentaltools python=3.12
    conda activate environmentaltools
    pip install -e /path/to/environmentaltools        # a clone of the repository

If you have the package as a file (``environmentaltools-<version>-py3-none-any.whl``)
instead of the repository, the last line is
``pip install /path/to/environmentaltools-<version>-py3-none-any.whl``.

Then tell it where BARRIER is. The module looks for it
(:func:`barrier_executable`) in this order:

1. the environment variable ``BARRIER_EXE``, best saved in the environment,
   once::

       conda env config vars set BARRIER_EXE=/path/to/Barrier/build/barrier
       conda activate environmentaltools              # again, to load it

   (or ``export BARRIER_EXE=...`` in your ``~/.zshrc`` on macOS, ``~/.bashrc``
   on Linux/WSL);
2. ``executable`` in the project file: a path, or a list of paths, one per
   computer (the first that exists is used), e.g.
   ``executable: [/Users/me/Barrier/build-mac/barrier, /home/me/Barrier/build/barrier]``;
3. ``barrier`` on the ``PATH``.

:Check: ``python -m environmentaltools.models.barrier --help`` lists the steps
   (``new``, ``base``, ``prepare``, ``run``, ``postprocess``, ``all``).


Step 3. Check the installation with the idealised channel
---------------------------------------------------------

:You need: steps 1 and 2.
:You get: a project that runs as it comes, to see the whole workflow before
   using your data. If something fails later, you will know it is the data, not
   the installation.

.. code-block:: bash

   python -m environmentaltools.models.barrier new barrier_demo
   python -m environmentaltools.models.barrier all barrier_demo/barrier.yaml

- ``new`` (:func:`new_project`) writes the project file
  ``barrier_demo/barrier.yaml``, the cases table ``barrier_demo/cases.xlsx``
  and the empty folder ``inputs/`` for your data. The project models a
  rectangular channel 20 km long, 300 m wide, bed at −5 m, Manning
  n = 0.025, from 1 to 15 January 2020, with a tide of 1 m at the mouth,
  50 m³/s from upstream and sea water of 36 psu. The table has two cases:
  ``base_case`` (the base case as it is) and ``001_manning_x1.1`` (Manning n of
  every section × 1.1).
- ``all`` runs the four steps (``base``, ``prepare``, ``run``,
  ``postprocess``): the base case, the cases, their runs and their analysis
  (series at three points in ``extract/`` and ``001_manning_x1.1`` against
  ``base_case`` in ``compare/``). A few seconds.

What you write stays next to ``barrier.yaml``; what the steps write goes in
``outputs/``, one folder per step, in the order of the work:

.. code-block:: text

   barrier_demo/
     barrier.yaml          you edit it (the four blocks)
     cases.xlsx            you edit it (the cases)
     inputs/               your data
     outputs/              written by the steps: delete it and run 'all' to start again
       1_base/             step base: base_case/ (what BARRIER reads) and report/ (figures and tables to check)
       2_prepare/          step prepare: one folder per case and cases_overview.xlsx
       3_run/              step run: the results of each case
       4_postprocess/      step postprocess: one folder per mode of the analysis

Each of them can go anywhere, with its key in ``barrier.yaml``: ``base_case``
and ``base_report_dir`` (step ``base``), ``cases_dir``, ``results_dir`` and
``postprocess_dir`` (e.g. the results on a large local disk, the rest in a
synced folder).

:Check: both cases end ``OK`` in the run and ``done`` in the table of the
   analysis at the end of the screen, and ``outputs/4_postprocess/`` has the
   figures of ``extract/`` and ``compare/``.

The project file ``barrier.yaml`` is the only file you edit from now on.
Every option is explained in the file itself, in four blocks in the order of
the work: **1 the model** (the base case: sections ``geometry``,
``parameters`` and ``simulation``), **2 the cases**, **3 the runs** and **4
the analysis**. The next steps fill them for your channel.

**Steps 4 to 12 done once.** The folder
``examples/models.barrier - E01 - synthetic_channel/`` of the repository is a
project that follows them on a synthetic estuary (a straight channel built from
a DEM and an axis, a tide with dates, one case): ``make_inputs.py`` (step 4),
``barrier.yaml`` as it is after steps 5 to 8 and a ``README.md`` with the
command of each step and what to check in the files it writes.


Step 4. Prepare your data
-------------------------

:You need: the data of your channel.
:You get: the input files of the model, in ``inputs/`` of your project (step 5).

This step is done **outside the workflow** and is the only one that depends on
your site: the workflow takes the inputs below as they are, so they must meet
their checklist. Each project prepares them with its own scripts (and, where
they help, other modules of ``environmentaltools``) and keeps those scripts
with the project.

**The DEM (topography and bathymetry together).** The section tables are taken
from it. Checklist:

- **one file**: a raster (GeoTIFF, VRT, ASCII grid…: the nearest cell is used,
  its nodata counts as a gap) or xyz points (``.xyz``/``.csv``/``.txt`` with
  ``x``, ``y``, ``z``: linear interpolation on their triangulation). A VRT
  that assembles several tiles counts as one file;
- **horizontal coordinates in metres**, the same as the channel axis;
- **heights in the vertical datum of the tide at the mouth**: BARRIER starts
  with the water at 0 m of that datum;
- **the bed under the water**: a LiDAR survey alone gives the water surface,
  not the bed;
- **covers the channel and both banks along the whole axis**, up to above the
  highest water you expect (``top_level`` of step 5) and as far from the axis
  as ``half_width``;
- **no gaps inside the channel**: a gap ends the profile there.

When the DEM comes from several sources (e.g. LiDAR above the water, a
bathymetric survey and a nautical chart below it), combining them is part of
this step: bring them to the same coordinates and datum, decide which one
rules where and how they join, and save the result as one file. Those choices
depend on each site and belong to the project, not to the workflow.

**The channel axis.** The line along which the sections are drawn. Checklist:

- a line (shapefile, GeoJSON, GeoPackage…) or a csv of points (columns ``x``,
  ``y``), read with :func:`read_axis`;
- in the coordinates of the DEM;
- drawn **from the upstream boundary to the mouth** (the first point is the
  upstream end);
- **inside the channel** along its whole length: BARRIER places the banks at
  ``|xl|`` and ``|xr|`` from it;
- smooth bends: the sections are normal to the axis smoothed with
  ``axis_smooth`` (step 5), and they must not cross each other in bends.

**The boundary conditions.** One series at each end of the channel, the level
or the discharge (which one, in step 7): usually the level at the mouth and the
river discharge upstream, as below.

**The level at the mouth** (downstream boundary). A csv of two columns: time
(dates, or seconds since the start of the run) and level (m), read with
:func:`read_series`. Checklist:

- in the same vertical datum as the DEM;
- covering the whole run, spin-up included (step 7);
- a step of minutes to an hour;
- **with dates** better than with seconds. Seconds have no day: the workflow
  takes them from ``start`` of the run, and a file whose seconds count from
  another day is shifted without an error. The only exception is a file of
  BARRIER (``tides.csv``, ``discharge.csv``…) taken from another case and
  kept next to its ``config.yaml``: its seconds count from that case's
  ``run.start_date``, and :func:`read_series` reads it by date. Any other
  file in seconds gives a warning in step 7 (``has no dates``).

The same holds for every series below (discharge, salinity).

Sources: a tide gauge; a harmonic prediction
(:func:`environmentaltools.spectral.harmonic_analysis <environmentaltools.spectral.analysis.harmonic_analysis>` +
:func:`environmentaltools.spectral.reconstruct_tidal_level <environmentaltools.spectral.analysis.reconstruct_tidal_level>`);
a global tide model
(:func:`environmentaltools.spectral.tidal_reconstruction_from_models <environmentaltools.spectral.analysis.tidal_reconstruction_from_models>`;
check its units and datum). Without data, a synthetic tide is written by the
workflow (step 7).

**The river discharge** (upstream boundary). A csv of two columns: time and
discharge (m³/s), covering the whole run; or a constant. Sources: gauging
stations, dam releases.

**The other condition of each end**, only where it is the one you have: the
discharge at the mouth (a gate, a lock or a pumping station; 0 if it is
closed) or a measured level upstream (a level gauge where the tide still
arrives and there is no dam). Same format: time and value.

**The salinity at the boundaries** (psu): the sea at the mouth and the river
water upstream, each one a value or a csv of two columns (time and psu, like
the tide), e.g. from a buoy, a station at the mouth or Copernicus Marine
(:doc:`environmentaltools.download <../download>`). A series needs a BARRIER
build from the commit ``994d6db`` (November 2026) on: older builds ignore it
without a warning (see `Annex D. Common problems`_). Not needed to study only
the levels.

**Optional.** Tributaries (hydrographs with their UTM position, written with
:func:`write_tributaries`); the points where you want series, e.g. the gauges
(a table with a name and the ``km`` to the mouth, step 11).

In the synthetic example (end of step 3), this step is ``make_inputs.py``: it
writes in ``inputs/`` the DEM, the axis and the tide of a synthetic estuary, as
your own scripts would write those of your channel.

:Check: each input meets its checklist. The DEM and the axis are checked
   again, in practice, by the report of step 6.


Step 5. Create your project and describe the channel
----------------------------------------------------

:You need: the DEM and the axis of step 4.
:You get: the section ``geometry`` of ``barrier.yaml`` filled for your channel.

Create the project (``barrier.yaml``, ``cases.xlsx`` and ``inputs/``, as in
step 3) and copy your files into ``inputs/``:

.. code-block:: bash

   python -m environmentaltools.models.barrier new my_estuary
   cp dem.tif axis.shp axis.shx axis.dbf axis.prj tide.csv discharge.csv my_estuary/inputs/

In ``my_estuary/barrier.yaml``, replace the idealised channel of the section
``geometry`` with yours (the arguments of :func:`build_geometry`; paths
relative to the project file):

.. code-block:: yaml

   geometry:
     type: dem
     dem: inputs/dem.tif
     axis: inputs/axis.shp
     dx: 200             # distance between sections along the axis (m)
     half_width: 2000    # profile length on each side of the axis (m): beyond the banks at top_level
     top_level: 5        # highest level of the tables (m): above the highest water expected
     check_level: 2      # level of the report and of the crossing check (m), e.g. the highest tide
     smooth: 500         # smoothing of the tables along the channel (m); null: as taken from the DEM

Other options: ``axis_smooth`` (m, smoothing of the axis for the direction of
the sections), ``level_step`` (vertical step of the tables, 0.05 m),
``bed_half_width`` (search the bed only near the axis, e.g. to skip a deeper
dock or another channel reached by long profiles in a meander),
``downstream_copies`` (the last sections copied from the one before
them). Values that change along the channel take
``{points: [[km, value], ...], coordinate: km}``.

The geometry is only the shape and the position of the channel. Manning n, Kh,
``Sf`` and β, which BARRIER reads from the same file
(``along_channel_data.csv``), are the calibration and go in the section
``parameters`` (step 7).

**Without a DEM** (theoretical studies, sensitivity tests, a first model
before the bathymetry is ready): ``type: prismatic`` and the arguments of
:func:`prismatic_geometry`, as in step 3. Rectangular or trapezoidal sections
with analytic tables (water depth ``h``, bottom width ``b``, side slope ``m``:
``A = b h + m h²``, ``B = b + 2 m h``, ``P = b + 2 h √(1 + m²)``); width and
bed can change along the channel, e.g. a convergent estuary:

.. code-block:: yaml

   geometry:
     type: prismatic
     length: 60000
     dx: 500
     bottom_width: 3000
     side_slope: 20
     convergence_length: 20000      # width × exp(-d / 20 km) upstream
     bed: {points: [[0, -8], [60, -3]], coordinate: km}
     top_level: 4

**With a geometry built elsewhere** (e.g. the one of a calibrated model, or one
built with other tools): ``type: files`` and the arguments of
:func:`geometry_from_files`. The tables and the sections are taken as they
are, every digit, and checked as a new geometry:

.. code-block:: yaml

   geometry:
     type: files
     cross_sections: inputs/cross-sections.csv
     sections: inputs/along_channel_data.csv   # x, z, xutm, yutm, AngMd, AngMi; its parameters are left out

**With an existing base case** (a folder with BARRIER's ``config.yaml`` and the
files it names, e.g. from a previous study): point ``base_case`` to it and set
``geometry: null``, ``parameters: null`` and ``simulation: null``; the
workflow then uses it as it is. Check its cross-section tables once (they must grow with the level; see
`Annex D. Common problems`_)::

    cs = barrier.read_csv("base_case/cross-sections.csv")
    if not barrier.check_cross_sections(cs).empty:
        cs, n = barrier.fix_cross_sections(cs)
        barrier.write_csv(cs, "base_case/cross-sections.csv")   # every digit is kept

Then go on with step 8.


Step 6. Build the geometry and check it
---------------------------------------

:You need: the section ``geometry`` of step 5.
:You get: ``outputs/1_base/base_case/cross-sections.csv`` (what BARRIER reads), and in
   ``outputs/1_base/report/`` the position and bed of the sections ``sections.csv``,
   the figures ``geometry.png`` and ``geometry_zoom.png`` and the table
   ``geometry_report.xlsx``.

.. code-block:: bash

   python -m environmentaltools.models.barrier base my_estuary/barrier.yaml

The step ``base`` (:func:`prepare_base`) builds the geometry
(:func:`prepare_geometry` → :func:`build_geometry`) and also writes the
parameters and the simulation with the values of the template (step 7 sets
yours). What
:func:`build_geometry` does, one function per stage:

1. :func:`section_lines`: sections every ``dx`` along the axis (equal steps,
   the first at the upstream end and the last at the mouth), normal to the
   axis smoothed with ``axis_smooth``. ``AngMi`` points to the left bank
   looking downstream and ``AngMd`` to the right one (radians from the east),
   as BARRIER reads them.
2. :func:`sample_profiles`: the DEM along each section line.
3. :func:`section_table`: one row per level, every ``level_step`` from the bed
   to ``top_level``. At each level the water fills the continuous stretch
   below it that contains the bed: a dip behind higher ground does not count
   until the level tops it, so the banks open and ``A`` and ``B`` grow with
   the level. ``B = xr − xl``, ``P`` along the wet profile, ``Rh = A / P``.
4. :func:`smooth_sections` (``smooth``): each table averaged with its
   neighbours along the channel. Tables taken one by one from a DEM jump from
   one section to the next and BARRIER answers with a saw-tooth mean level; in
   the Guadalquivir ``smooth = 500`` m (sections every 130–200 m) removed it
   and changed the tidal volume by −0.4 %.

   The smoothing moves area from one section to its neighbours, within about
   three times ``smooth`` (1.5 km with 500 m), and keeps the volume of each
   reach. So one section can end up with twice or half the area it has in
   the DEM: when a section crosses the entrance of a marsh or a floodplain,
   it alone takes all the area of the marsh, and the smoothing shares that
   area with the sections next to it. In the Guadalquivir (``smooth = 500``):

   .. list-table::
      :header-rows: 1
      :widths: 34 33 33

      * - Reach
        - Volume below 2 m
        - Volume below 5 m
      * - Whole channel
        - −0.5 %
        - −0.0 %
      * - Last 3 km (mouth)
        - −1.0 %
        - −0.7 %
      * - km 11–17 (marsh entrances)
        - −0.5 %
        - −0.5 %

   while single sections changed much more: at the mouth, km 0.8, from
   10 000 to 21 000 m² at 5 m (a floodplain opens at 5 m between km 2.4 and
   km 1.0), and at km 15.6, from 13 600 to 8 800 m² at 2 m (the entrance of a
   marsh, 10 km wide at that level, shared with its neighbours). The
   smoothing also removes noise of the DEM (km 92.6: 142 m² between 485 and
   240 m², 380 m² after smoothing).

   Read the table of a smoothed section as the mean of its surroundings, not
   as the profile at that line. For BARRIER this is what matters: the water
   that each reach stores and lets through with the tide. If a place needs
   its own area (a dock, the entrance of a marsh, a narrowing), use a smaller
   ``smooth``, and compare ``geometry_report.xlsx`` with and without it.
5. :func:`copy_downstream` (``downstream_copies``): the last sections copied
   from the one before them. A bed slope in the last sections made BARRIER
   blow up at the mouth in the Guadalquivir.

``sections.csv`` gets the bed of each section, the axis position and the
angles (``GEOMETRY_COLUMNS``); step 7 adds the parameters to them to write
``along_channel_data.csv``.

:Check: in ``geometry.png``, the sections in plan, the bed and the width
   along the channel (no unexpected jumps) and four example sections: the
   table (banks at each level) over the DEM along the section line, which it
   must follow. In ``geometry_zoom.png``, four reaches of 3 km in detail (DEM,
   axis and sections; first those with a warning, unless it is common to
   more than 10 % of the sections): each section in grey, whole (to the top
   of its table), and in blue its wet line at ``check_level``; there you see
   whether the sections cross each other in a bend or leave the channel. The
   blue lines are short where the banks are high: the table goes on to
   ``top_level``. In ``geometry_report.xlsx`` (one row
   per section) and in the warnings on the screen:

   .. list-table::
      :header-rows: 1
      :widths: 22 40 38

      * - Column
        - Meaning
        - What to do
      * - ``open_end``
        - The water reaches the end of the profile or a gap of the DEM at
          ``top_level``
        - A larger ``half_width``, or fill the DEM (step 4)
      * - ``crosses_next``
        - The wet line at ``check_level`` crosses the next section (in a
          bend)
        - A larger ``axis_smooth`` or ``dx``
      * - ``bed_ridge``
        - Highest ground between the bed and the axis, above the ground at
          the axis (m). More than 1 m: the bed is in another channel (in the
          Guadalquivir, 3 km away behind +10 m of ground) and the table is
          that of the other channel
        - ``bed_half_width`` (a few hundred metres: the bed is then searched
          near the axis)
      * - ``area_jump``
        - Change of the area between neighbours, ``|Δ ln A|``
        - Large jumps: ``smooth``
      * - ``bed``
        - Bed elevation of each section
        - At 0 m or above, the section starts dry: check the DEM there

Change the section ``geometry`` and run ``base`` again until the report is
clean.


Step 7. Set the parameters and the simulation
---------------------------------------------

:You need: the geometry of step 6, the period to simulate and the boundary
   data of step 4.
:You get: ``outputs/1_base/base_case/along_channel_data.csv`` (geometry and parameters, in
   the order BARRIER reads them), ``outputs/1_base/base_case/config.yaml`` (BARRIER's
   configuration) and the boundary series, one at each end (usually
   ``outputs/1_base/base_case/tides.csv`` and
   ``outputs/1_base/base_case/discharge.csv``).

**The parameters.** The section ``parameters`` holds the calibration of the
model on that geometry (:func:`prepare_parameters`), each parameter with its
own entry: a number (the same in every section) or a profile with the
positions in km to the mouth, written in the file when it is short and in a
csv when it is long:

.. code-block:: yaml

   parameters:
     nmann: {file: inputs/nmann.csv}     # csv of km to the mouth and value (e.g. 806 values)
     Sf: 1
     kh: {points: [[0, 70.1], [17.15, 70.1], [19.15, 250.1], [32.8, 250.1]]}   # linear between points
     beta: 1
     config:                             # calibrated options of BARRIER's config.yaml
       transport: {salinity: {kh_discharge_exponent: 0.8, kh_reference_discharge: 20}}

A profile takes ``points`` (linear interpolation), ``steps`` (piecewise
constant from each km), ``file`` (read with :func:`read_profile`; numbers
read exactly), ``sigma`` (Gaussian smoothing, in sections) and
``coordinate: x`` to give the positions in m from the upstream boundary
instead of km. Since the positions are along the channel and not section by
section, the same parameters fit any set of sections, e.g. a new geometry
after a survey. Parameters not given take ``nmann = 0.03`` (with a warning),
``Sf = 1`` and ``beta = 1``; without ``kh`` BARRIER uses
``transport.salinity.dispersion_kh``. ``config`` is merged into the
``config.yaml`` of the simulation and wins over its ``config``.

While calibrating, the trials are cases (step 8); when the calibration is
closed, its values go in ``parameters``: the base case is then the calibrated
model and the cases are changes of it. Changing a parameter rewrites
``along_channel_data.csv`` only: the geometry is not built again.

:Check: ``outputs/1_base/report/parameters.png`` (each parameter along the channel).

**The simulation.** In ``barrier.yaml``, the section ``simulation`` (the
arguments of :func:`new_base_case`):

.. code-block:: yaml

   simulation:
     start: 2008-07-01             # spin-up included (see below)
     end: 2008-11-30
     tide: inputs/tide.csv         # the mouth: csv (date or seconds, level); a number; or {amplitude: 1.0, period_hours: 12.42}
     discharge: inputs/discharge.csv   # upstream: csv (date or seconds, m3/s) or a number
     salinity: inputs/mouth_salinity.csv   # sea at the mouth (psu): a number or a csv; null: no salinity (faster,
                                           # to calibrate the levels)
     river_salinity: 0.6           # river water upstream (psu): a number or a csv (default 0)
     config:                       # any other option of BARRIER's config.yaml
       hydrodynamics: {lateral_storage: true}   # use the column Sf

**The boundary conditions.** Each end takes one condition, the level or the
discharge, never both and never none (``base`` stops and says so). The key
you write chooses it:

.. list-table::
   :header-rows: 1
   :widths: 14 16 22 48

   * - End
     - Condition
     - Key
     - When
   * - Mouth
     - Level
     - ``tide``
     - The sea: a tide gauge, a harmonic prediction or a synthetic tide. The
       usual one.
   * - Mouth
     - Discharge
     - ``mouth_discharge``
     - A gate, a lock or a pumping station with a known discharge (m³/s,
       positive towards the sea); ``0``: a closed mouth.
   * - Upstream
     - Discharge
     - ``discharge``
     - A dam or a weir, or a gauging station where the tide does not reach.
       The usual one; ``0``: a closed end.
   * - Upstream
     - Level
     - ``upstream_level``
     - A level gauge where the tide still arrives and there is no dam.

With a discharge upstream, that end is a wall for the tide: the wave arrives
and is reflected, and the river crosses the wall (with ``0``, nothing crosses
it). That is right at a dam or a weir, or where the tide no longer arrives. If
the tide still reaches the end of your channel and there is no dam there, the
wave would be reflected where in reality it goes on: extend the channel
upstream until the tide does not reach, or give the measured level there.
With a level, there is no wall: the water enters or leaves as the flow
decides, and the tide goes on upstream. The level must be in the vertical
datum of the geometry, as the tide.

Each value is a csv, a number or, for a level, a synthetic tide, as ``tide``.
These four are the only conditions that work in BARRIER. BARRIER also reads
the types ``free`` and ``reflective``: ``free`` imposes nothing (with a tide at
the other end the water enters or leaves without control) and ``reflective``
is a discharge of 0; :func:`check_config` reports them, also when a case sets
them through ``config`` (see `Annex G. Every option of config.yaml`_).
``mouth_discharge`` and ``upstream_level`` need BARRIER from the commit
``6703828`` (December 2026) on; older builds do something else without a
warning (see `Annex D. Common problems`_).

.. code-block:: bash

   python -m environmentaltools.models.barrier base my_estuary/barrier.yaml

Only the simulation is written again (the geometry has not changed). The
series files are read with :func:`read_series` and written as BARRIER wants
them: seconds since ``start`` (the salinity series as ``mouth_salinity.csv``
and ``river_salinity.csv``, with ``value`` of the boundary set to their mean). The ``config.yaml`` (from the template
``config_template.yaml``) has what BARRIER needs and does not check by itself
(see `Annex D. Common problems`_):

- ``initial_conditions`` (water at rest at 0 m) and ``forcing``;
- the TVD limiter enabled and wetting and drying;
- the condition of each end (its type and its series);
- with ``salinity``: sea water entering at the mouth, fresh water upstream,
  ``dispersion_kh`` of 100 m²/s where ``along_channel_data.csv`` has no
  ``kh``, and the density depending on the salinity (``beta: 0.00076`` 1/psu,
  as in the Guadalquivir; BARRIER's default, 0, would leave the salt as a
  passive tracer);
- ``courant_number: 0.3``; lower it (0.15) if a run blows up.

**Spin-up.** The run starts with the water at rest and, with salinity, fresh
everywhere: start before the period you want to analyse (days for the tide,
weeks or months for the salt). As a reference, the Guadalquivir geometry (806
sections) runs 5 days of real tide and discharge in about 40 s, and the salt
has entered only 25 km after them.

**Tributaries.** Write them in the base case folder with
:func:`write_tributaries` and name the file in
``simulation.config: {hydrodynamics: {forcing: {tributaries_file: tributaries.csv}}}``.

:Check: ``outputs/1_base/report/forcings.png`` (the condition of each end,
   named in each panel, and the salinity of the sea and of the river as BARRIER
   will read them, over the period of the run, with 5 % shaded on each side to see that
   the series cover it), the warnings on the screen (a series that does not
   cover the run, a missing geometry file) and
   ``outputs/1_base/base_case/config.yaml``. Every file of the
   base case belongs to a section of ``barrier.yaml``: change the section, not
   the file (an edited file is written again; a copy is kept in
   ``outputs/1_base/report/edited``).


Step 8. Define the cases
------------------------

:You need: the base case of steps 6 and 7.
:You get: ``cases.xlsx`` with your cases, one row per case.

Every case is the base case plus changes: the calibration trials, the
scenarios. ``new`` wrote ``cases.xlsx`` with two examples (``base_case`` and
``001_manning_x1.1``), every usual column already in place, and a ``legend``
sheet. Keep ``base_case`` as the first row, without changes (block 4 compares
every case with it), and replace or add the rest. One row per case, one column
per change; **an empty cell means "as in the base case"**. Each column is a
key of a section of ``barrier.yaml``, ``<section>.<key>``:

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Column
     - Meaning
   * - ``case``
     - Name of the case and of its folder: ``base_case`` first, then the
       others numbered in the order they are run, ``001_name``,
       ``002_name``…, so that the folders sort in that order. Renaming a case
       creates a new folder; ``prepare`` lists the old one, which it does not
       remove.
   * - ``description``, ``_anything``
     - Free text, ignored.
   * - ``simulation.end``, ``simulation.courant_number``,
       ``simulation.timestep``
     - As in the section ``simulation``: end of the run (a date; the boundary
       series of the base case must cover it), Courant number, output
       interval (s).
   * - ``simulation.salinity``, ``simulation.river_salinity``
     - Sea salinity at the mouth and of the river (psu), constant.
   * - ``parameters.nmann``, ``parameters.Sf``, ``parameters.kh``,
       ``parameters.beta``
     - As in the section ``parameters``: a number (every section), a csv of km
       and value next to the table, or ``[[km, value], …]`` (linear in
       between, constant beyond).
   * - ``parameters.nmann_scale``, ``parameters.kh_scale``…
     - The profile of the base case × a number.
   * - ``executable``
     - Name of a build of ``executables`` (block 3), or a path.
   * - ``config.<path in config.yaml>``
     - Any option of BARRIER (`Annex G. Every option of config.yaml`_), as
       under ``config`` of the sections ``simulation`` and ``parameters``, e.g.
       ``config.transport.salinity.boundary_conditions.downstream.inflow_mixing_alpha``.
       Not in the template: add the column to the right when a case needs
       it. An option of a particular build (e.g.
       ``config.transport.salinity.kh_discharge_exponent``) works only with
       that build: BARRIER ignores an unknown option without a warning.

Advanced, for anything else:

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Column
     - Meaning
   * - ``along_channel.<column>.<option>``
     - Section parameters with every option: ``value``, ``scale`` (a number or
       ``[[km, factor], …]``), ``add``, ``points``, ``steps``
       (``[[from, value], …]``), ``sigma`` (Gaussian smoothing, in sections),
       ``file`` (csv), ``coordinate`` (``x`` or ``km``).
   * - ``files.<name in the case>``
     - File that replaces that input as it is (BARRIER format), e.g.
       ``files.tides.csv = tides_2010.csv``.

**Where each change goes.** A case changes two files of its folder:

- ``parameters.*`` changes a column of ``along_channel_data.csv``: one value
  per section, fixed during the whole run (e.g. ``parameters.kh`` is Kh(x)).
- ``simulation.*`` and ``config.*`` change ``config.yaml``: options of the
  run, read by BARRIER while it runs. An option that makes a parameter vary in
  time is one of these, not a column: e.g. the discharge-dependent Kh of the
  build ``feature/kh-discharge``, Kh(x, t) = Kh(x)·(Qm(t)/Qref)^m, takes Kh(x)
  from the column and m, Qref and the window of the mean discharge Qm from
  ``config.transport.salinity.kh_discharge_*``.

For example, ``along_channel.kh.scale = [[0, 0.7], [20, 0.7], [22, 1], [105, 1]]``
with ``along_channel.kh.coordinate = km`` multiplies Kh by 0.7 in the first
20 km from the mouth and leaves it unchanged beyond km 22. A long profile is
easier to write under ``cases:`` in ``barrier.yaml`` (examples in the file);
both can be used.

Which parameters to change, and in which order, to calibrate: see
`Annex C. Key parameters and calibration`_.

:Check: the names of the cases are unique and every column name is a key of
   the ``legend`` sheet.


Step 9. Prepare the cases and review them
-----------------------------------------

:You need: ``cases.xlsx`` of step 8.
:You get: one folder per case in ``outputs/2_prepare/`` (what BARRIER reads) and
   ``outputs/2_prepare/cases_overview.xlsx``.

.. code-block:: bash

   python -m environmentaltools.models.barrier prepare my_estuary/barrier.yaml

The step ``prepare`` (:func:`prepare`) copies the base case into
``outputs/2_prepare/<case>/`` and applies the changes of its row; the run takes the name of
the case (``run.name`` of its ``config.yaml``), so its output is
``<case>_barrier_sim_….nc`` and its log ``<case>.log`` (a column
``config.run.name`` gives another one). Each folder also gets
``variant.json`` (the changes), ``base_signature.txt`` (to know when the case
is out of date) and ``section_parameters.png`` (n, Kh, Sf and β of the case
against the base case).

The base case (``outputs/1_base/base_case/``) never changes with the cases: it is the
starting point, and each case is a copy with the changes of its row. An option
that only a case adds (e.g. a ``config.*`` column) is therefore only in that
case's ``outputs/2_prepare/<case>/config.yaml``, not in
``outputs/1_base/base_case/config.yaml``.

:Check: **before running**, ``outputs/2_prepare/cases_overview.xlsx``: every value of
   ``config.yaml`` and every input file, base case and cases side by side, in
   orange what differs from the base case; the sheet ``section_parameters``
   gives the minimum, mean and maximum of n, Kh, Sf and β of each case. Check
   also the warnings of the screen: ``prepare`` warns about settings known to
   give a wrong result without an error (:func:`check_config`). To see a case
   as BARRIER will read it, open its ``outputs/2_prepare/<case>/config.yaml`` and
   ``along_channel_data.csv``.

:func:`create_case` creates one case folder from a base case, outside a
project.


Step 10. Run the cases
----------------------

:You need: the cases of step 9 and BARRIER (step 2).
:You get: ``outputs/3_run/<case>/``: the NetCDF output, ``barrier_console.txt``
   (the screen output) and ``done.json``; ``outputs/3_run/run_log.csv``.

.. code-block:: bash

   python -m environmentaltools.models.barrier run my_estuary/barrier.yaml
   python -m environmentaltools.models.barrier run my_estuary/barrier.yaml --case base_case   # only some cases
   python -m environmentaltools.models.barrier run my_estuary/barrier.yaml --again            # repeat finished ones

The step ``run`` (:func:`run`) runs the cases without ``done.json``, one after
the other. A run is accepted only if it writes a new NetCDF with time steps,
readable in full and without NaN: BARRIER ends with code 0 even when it could
not read its configuration, so its return code is not enough.

In block 3 of ``barrier.yaml``:

- ``executable``: see step 2;
- ``executables``: several builds by name (e.g. two numerical schemes),
  ``{maccormack: [...], conservative: [...]}``, chosen per case with the
  column ``executable``; those cases ignore ``BARRIER_EXE``;
- ``work_dir: true``: BARRIER writes in the local temporary folder and the
  files are moved to ``outputs/3_run/`` at the end. Set it when the project is in a
  synced folder (Synology, OneDrive) or on ``/mnt/c`` from WSL;
- ``timeout_hours``: maximum run time per case.

:Check: ``[1/2] base_case: OK (0.04 min)`` on the screen for every case. A
   failed case: open ``outputs/3_run/<case>/barrier_console.txt`` first, then
   `Annex D. Common problems`_; ``run`` goes on with the next case. The
   outputs are described in `Annex B. The outputs`_.

:func:`run_case` runs one case folder, outside a project.


Step 11. Analyse the results
----------------------------

:You need: the results of step 10.
:You get: ``outputs/4_postprocess/<mode>/``: one folder per mode of block 4.

Block 4 has three modes, each with its section in ``barrier.yaml`` (a mode
without its section is not done) and its folder in ``outputs/4_postprocess/``:

- ``extract``: any variable at any point → ``extract/<case>/``;
- ``compare``: pairs of runs → ``compare/<a>_vs_<b>.xlsx`` and ``.png``;
- ``observations``: the cases against measurements, to calibrate →
  ``observations/``.

``external`` names other BARRIER outputs (a NetCDF or a results folder, e.g. a
model of an earlier task), used like a case in the three modes.

.. code-block:: yaml

   external: {old_model: ../old_runs/calibration/}
   extract:
     points: inputs/gauges.xlsx      # or {Mouth: 0, Gauge: 20} (km to the mouth) or {S12: {section: 12}}
     variables: [eta, S]             # any (time, x) variable of the output (Annex B)
     window_hours: 25                # tidal mean of series and maps
     along_channel: {variable: S, levels: [1, 5, 10, 20]}
   compare:
     reference: base_case            # every case against this one
     pairs: [[001_rough, old_model]] # and these pairs [a, b] (a − b)

.. code-block:: bash

   python -m environmentaltools.models.barrier postprocess my_estuary/barrier.yaml            # the three
   python -m environmentaltools.models.barrier postprocess my_estuary/barrier.yaml compare    # only one

The step ``postprocess`` (:func:`postprocess`) processes the new results only;
a mode is done again for every case when its section changes (it keeps the
section it used in ``<mode>/<mode>_settings.json``) or with ``--again``. Other
changes of ``barrier.yaml``, such as a new case, leave the cases already
processed as they are.

**Extract** writes in ``extract/<case>/``:

- ``timeseries.xlsx``: one sheet per variable (one column per point, named
  ``"<name> (km <km of the section used>)"``), the sheet ``points`` (section
  used and its UTM position), ``forcings`` (discharge and level at both ends,
  read from the output: at each end the imposed one equals its series) and a
  ``legend``;
- ``timeseries_<variable>.png``: raw series and tidal mean at each point;
- ``along_channel_<variable>.png``: the variable in every section against
  time, with contour lines (the tidal-mean window leaves the first and last
  12 h empty).

A point is given by its km (the closest section) or by its section number
(``0`` = upstream boundary; a section number changes with the geometry);
``points: all`` takes every section (``S000``, ``S001``…). ``figures: false``
leaves the figures out (with more than 40 points there is no figure of the
series anyway), and ``format: csv`` writes ``timeseries_<variable>.csv``,
``forcings.csv``, ``legend.csv`` and ``points.csv`` instead of the xlsx.

Several extractions, each with its options, go under their names, in
``extract/<name>/<case>/``; changing one does not redo the others, and
``enabled: false`` keeps one in ``barrier.yaml`` without doing it:

.. code-block:: yaml

   extract:
     stations:
       points: {Mouth: 0, Gauge: 20}
       variables: [eta, S]
     every_section:
       enabled: true                 # false: kept here, not done
       points: all
       variables: [eta, S]
       figures: false
       format: csv

**Compare** writes, for each pair ``[a, b]``, ``compare/<a>_vs_<b>.xlsx``
(RMSE and maximum difference of ``a − b`` per variable and per section, over
the dates of both; ``tolerances`` sets what counts as equal) and ``.png``
(level over the first days and tidal-mean salinity at four stations). The two
runs can have different sections (another geometry): ``b`` is then
interpolated in km to the sections of ``a`` (column ``sections`` of the
summary).

:Check: the forcings sheet reproduces the series of step 7, and the figures
   make sense (tide entering the whole channel, salinity between 0 and the sea
   value).

**The cases against the observations (to calibrate).** The stations with data
are not the points above: they are set apart, in the section ``observations``
of block 4, with two files prepared in step 4:

- the observations: a CSV with the time (UTC) in the first column and one
  column per station (m, psu…), empty where there is no data;
- the stations: one row per station with ``name`` (a column of the first file),
  ``variable`` (of the output: ``eta``, ``S``…), ``datum`` (``none`` for a level
  without a known zero, e.g. a pressure gauge), ``km`` and/or ``x``, ``y``
  (coordinates of the model) and ``note``.

.. code-block:: yaml

   external: {old_model: ../old_runs/calibration/}   # other outputs, compared like a case
   observations:
     file: inputs/observations.csv
     stations: inputs/stations.csv
     start: 2008-08-01               # comparison period, without the spin-up
     end: 2008-09-27
     window_hours: 25                # tidal mean of the variables other than the level

.. code-block:: bash

   python -m environmentaltools.models.barrier postprocess my_estuary/barrier.yaml observations

(``postprocess`` without a mode also does it, after the other two.) Each
station takes the section of each output closest to its ``x, y`` (or to its
``km``), and the model is interpolated to the instants of the observations.
It writes in ``outputs/4_postprocess/observations/``:

- ``observations.xlsx``: sheet ``summary`` with the main metrics of each station
  and the cases side by side (and their mean over the stations), one sheet per
  variable with every metric and the section used, and ``outputs``. Level:
  bias and RMSE (only with a datum), RMSE of the oscillation, tidal range, high
  and low water per cycle and peak lag. Other variables: bias, RMSE and
  correlation, instantaneous and of the tidal mean;
- ``<case>_<variable>_<month>.png`` (e.g. ``base_case_S_2008-08.png``): one
  figure per calendar month of the period (or per ``figure_days`` days), one
  panel per station, observed and model as they are, tide by tide, with the
  bias and RMSE of that month in the title of each panel.

It is done again, for every case, when the observations, the stations, the
section ``observations`` or ``external``, or a result change. To calibrate:
add a case to ``cases.xlsx``, then ``prepare``, ``run`` and
``postprocess … observations``, and read the sheet ``summary``.

:Check: the station is in the section you expect (columns ``km_section`` and
   ``distance_m``), and the model at the boundary station repeats the observed
   series.

**Anything else, from Python.** :func:`extract_points` gives the model series
at any point, ready for any other analysis::

    ds = barrier.read_output("results/reference")                 # folder or .nc
    points, series = barrier.extract_points(ds, {"Mouth": 0, "Gauge": 20}, ["eta", "S"])
    sub = barrier.tidal_mean(series["S"], 25, barrier.time_step_hours(ds))

    outputs = barrier.read_project(project)                       # {case: Dataset}
    summary, per_section = barrier.compare(outputs["reference"], outputs["rough"])

    barrier.plot_point_series(series["eta"], "level (m)", file_name="eta.png")
    barrier.plot_along_channel(ds, "S", file_name="salinity.png")
    barrier.plot_comparison(outputs["reference"], outputs["rough"], stations_km=[0, 5, 10])
    barrier.plot_section_parameters({"base": barrier.read_csv("outputs/1_base/base_case/along_channel_data.csv"),
                                     "rough": barrier.read_csv("outputs/2_prepare/rough/along_channel_data.csv")})

Any other analysis works on the ``xarray.Dataset`` directly, e.g. the salt
intrusion length as the largest ``km`` where the tidal-mean salinity exceeds
1 psu.


Step 12. Change something and run again
---------------------------------------

Every step only does what is pending, so you can change anything and run the
same steps again (or ``all``, which runs the four in a row):

.. code-block:: bash

   python -m environmentaltools.models.barrier all my_estuary/barrier.yaml

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - You change
     - What is redone
   * - the section ``geometry`` or one of its files
     - the geometry and ``along_channel_data.csv``, then every case (prepare,
       run, postprocess)
   * - the section ``parameters`` or one of its files
     - ``along_channel_data.csv`` (not the geometry), then every case; its
       ``config``: the ``config.yaml``
   * - the section ``simulation`` or one of its series
     - the ``config.yaml`` and series of the base case, then every case
   * - a row of ``cases.xlsx``, or a file of ``files.*``
     - that case
   * - a new row
     - the new case only
   * - a section of block 4 (``extract``, ``compare``, ``observations``) or
       its files
     - that mode for every case, without running them

``prepare`` prints why a case is created again. Cases removed from the table
are reported, and their folders kept until you delete them. ``base --again``,
``run --again`` and ``postprocess --again`` redo their step anyway.


Annex A. BARRIER files
----------------------

A **case** is a folder with BARRIER's ``config.yaml`` and the files it names
(paths relative to that folder). The workflow writes them all; this annex is
for reading them, or for preparing a base case by hand. All tables are CSV,
comma-separated, with a header line that starts with ``;`` (lines starting
with ``;`` or ``#`` are comments). Read and write them with :func:`read_csv`
and :func:`write_csv`, which keep every digit (rounding a table changes the
results). :func:`input_files` lists the files named by a ``config.yaml``.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - File (key in ``config.yaml``)
     - Content
   * - ``along_channel_data.csv`` (``geometry.along_channel_file``)
     - One row per section: ``x`` (m), ``z`` bed (m), ``nmann`` (s/m\ :sup:`1/3`),
       ``xutm``, ``yutm`` (m), ``AngMd``, ``AngMi`` (bank angles, radians),
       ``beta``, ``Sf`` (≥ 1, optional), ``kh`` (m²/s, optional). **Read by
       position, not by name**: keep this order. Written by the step ``base``
       from the geometry and the parameters (:func:`apply_parameters`);
       changed with :func:`set_section_parameter` / :func:`section_profile` or
       from the cases table.
   * - ``cross-sections.csv`` (``geometry.cross_sections_file``)
     - Several rows per section (same ``x``), one per water depth ``eta``
       (m above the bed): ``x, z, eta, B, A, P, Rh, sigma, xl, xr, beta``.
       Checked and corrected with :func:`check_cross_sections` and
       :func:`fix_cross_sections`.
   * - Condition at the mouth: the level (``tides.csv``) or the discharge
       (``mouth_discharge.csv``)
       (``hydrodynamics.boundary_conditions.downstream.file``)
     - ``seconds since run.start_date, level (m)``, same vertical datum as
       ``z``, or ``seconds, Q (m³/s)``. Written from a dated series with
       :func:`write_series`.
   * - Condition upstream: the discharge (``discharge.csv``) or the level
       (``upstream_level.csv``)
       (``hydrodynamics.boundary_conditions.upstream.file``)
     - ``seconds, Q (m³/s)`` or ``seconds, level (m)``; :func:`write_series`.
   * - Tributaries (``hydrodynamics.forcing.tributaries_file``)
     - Number of hydrographs, then for each one its UTM position and
       ``seconds, Q`` rows. It enters at the closest section.
       :func:`write_tributaries`.
   * - Salinity at the boundaries, initial salinity
       (``transport.salinity...``)
     - A constant (``value``) or a series file (``file``: ``seconds, psu``;
       read only by BARRIER from the commit ``994d6db`` on);
       ``initial_file`` is read but not used: the salinity starts at 0
       (BARRIER warns from ``d8d37a2``).
   * - Temperature, heat flux, sediment (``transport.temperature``,
       ``transport.sediment``)
     - Series and properties files (only if those modules are enabled).

**Dated series → BARRIER.** BARRIER wants seconds since ``run.start_date``.
:func:`write_series` converts a series indexed by date, checks that times grow
and warns if it starts after the start of the run::

    start = barrier.start_date(barrier.read_config("base_case"))
    barrier.write_series(tide, "base_case/tides.csv", start=start, names=("time_seconds", "level_m"))

**The** ``config.yaml``. Main sections (every option, its default and what it
does: `Annex G. Every option of config.yaml`_):

- ``run``: ``name``, ``start_date``, ``end_date`` (or ``duration`` in s),
  ``timestep`` (output interval, s), ``output_variables`` (a list or ``full``),
  ``log_level``, ``continue_simulation`` / ``continue_netcdf_path`` (hot start
  from a previous output).
- ``geometry``: the two geometry files.
- ``hydrodynamics``: ``initial_conditions.type`` (``calm``: level 0 and Q = 0),
  ``boundary_conditions`` (``discharge`` or ``elevation`` at each end, the only
  types that work: Annex G),
  ``forcing``, ``courant_number``, ``tvd_limiter``, ``dry_bed``,
  ``manning_eta``, ``lateral_storage``…
- ``transport``: ``salinity`` (``enabled``, ``dispersion_kh``, ``beta``,
  ``baroclinic``, boundary conditions), ``temperature``, ``sediment``,
  ``density``.
- ``smoothing``: optional smoothing of the bathymetry and of the solution.


Annex B. The outputs
--------------------

In ``outputs/3_run/<case>/``:

- ``<name>_barrier_sim_<date>_CS<sections>_T<days>d_dt<s>_BC<types>_<options>.nc``:
  the NetCDF output (``SAL``, ``TVD``, ``DRY``, ``CFL<courant×100>`` in the name
  tell the options used). The full ``config.yaml`` is stored inside
  (``yaml_configuration``), and the start date in the global attribute
  ``time_offset``.
- ``barrier_console.txt``: the screen output (first place to look when a case
  fails); the log file, if ``log_level`` > 0.
- ``done.json``: marks the case as finished (build used, minutes).

Variables (dimensions ``(time, x)`` unless noted; which ones are written is set
by ``run.output_variables``):

.. list-table::
   :header-rows: 1
   :widths: 16 54 30

   * - Variable
     - Meaning
     - Units
   * - ``time``, ``x``
     - Seconds since ``time_offset``; distance from the upstream boundary
     - s, m
   * - ``eta``
     - Free surface elevation (same datum as ``z`` and the tide)
     - m
   * - ``level``
     - Water depth
     - m
   * - ``A``, ``Rh``
     - Wetted area, hydraulic radius
     - m², m
   * - ``Q``, ``U``
     - Discharge (positive towards the mouth), mean velocity
     - m³/s, m/s
   * - ``q``
     - Lateral inflows
     - m³/s
   * - ``S``, ``T``, ``rho``
     - Salinity, temperature, density
     - psu, °C, kg/m³
   * - ``Qb``, ``Qs``, ``Qt``
     - Bed-load, suspended and total sediment transport
     - m³/s
   * - ``xl``, ``xr``; ``xl_utm_*``, ``xr_utm_*``
     - Left and right banks (distance to the axis; UTM coordinates)
     - m
   * - ``n``, ``Sf``, ``Kh`` (dimension ``x``)
     - Manning n, storage factor and dispersion used
     - s/m\ :sup:`1/3`, –, m²/s

:func:`read_output` opens the newest output of a folder with ``xarray`` and adds
the coordinates ``date`` (on ``time``) and ``km`` (on ``x``) and, when the bank
coordinates are written, ``W``: the surface width between banks (m), consistent
with ``A`` (see :func:`bank_width`).


Annex C. Key parameters and calibration
---------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 24 20 56

   * - Parameter
     - Where
     - Effect
   * - Manning ``nmann``
     - ``along_channel_data``
     - Friction: damping and delay of the tide along the channel. First
       parameter of the level calibration. The n BARRIER uses is the one of the
       file, constant in each section, unless ``manning_eta`` or
       ``murillo_condition`` change it (below).
   * - ``manning_eta``
     - ``hydrodynamics``
     - n × a factor from 1.0 (level at 0 m or below) to 1.2 (level 1 m above
       0 or more): more friction at high water. Up to the commit ``54fae65``
       of BARRIER the factor took the water depth instead of the level, so it
       was 1.2 in any section deeper than 1 m: a constant n 20 % above the
       one of the file (friction × 1.44). A model calibrated with those builds
       is reproduced, without them, with ``manning_eta: false`` and n × 1.2
       (Guadalquivir 2008: within 7 mm).
   * - ``murillo_condition``
     - ``hydrodynamics``
     - Stability: lowers n where it exceeds
       n\ :sub:`crit` = 0.6·√(2 Rh\ :sup:`2/3` / (g Δx)), i.e. where the
       section is shallow or far from its neighbours. At the end of the run
       the screen says in how many sections and how much (from the commit
       ``f7eae93``; e.g. Guadalquivir 2008, n = 0.025, sections every 200 m: 13
       sections at low water, down to 0.945 × n). Before that commit a section
       kept the lowest n of the run, usually that of the calm start.
   * - Storage factor ``Sf`` (≥ 1)
     - ``along_channel_data``
     - Lateral storage (marshes, side areas that store water without carrying
       momentum): slows and damps the tide. Ignored (``Sf = 1``) unless
       ``hydrodynamics.lateral_storage: true``.
   * - Dispersion ``kh`` (m²/s)
     - ``along_channel_data`` (or ``transport.salinity.dispersion_kh``, constant)
     - Salt intrusion length. First parameter of the salinity calibration.
       ``kh_discharge_exponent``, ``kh_reference_discharge``,
       ``kh_discharge_window_hours`` and ``kh_discharge_max`` make it depend on
       the river discharge: ``Kh(x, t) = Kh(x)·(Qm(t)/Qref)^m``.
   * - ``beta``
     - ``along_channel_data``, ``cross-sections``
     - Momentum (Boussinesq) coefficient; usually 1.
   * - ``courant_number``
     - ``hydrodynamics``
     - Stability and run time. Lower it if the solution blows up (0.15 in the
       Guadalquivir calibration). A value above the maximum of the limiter
       (0.6 ``minmod``, ``vanleer``, ``vanalbada``; 0.4 ``roe``; 0.9 without
       TVD) is lowered to it: ``prepare`` warns (:func:`check_config`), and
       BARRIER says so on the screen from the commit ``bf0ce7d``. Without a
       value BARRIER takes 0.9 × a safe value of the limiter (0.225 with
       ``minmod``).
   * - ``tvd_limiter``
     - ``hydrodynamics``
     - Flux limiter (``minmod``, ``vanleer``…). Keep it enabled (see
       `Annex D. Common problems`_).
   * - ``inflow_mixing_alpha``
     - ``transport.salinity.boundary_conditions.downstream``
     - Salinity that enters on the flood: a mix of the ocean value and the
       interior one.

**Calibration with the workflow.** Each trial is a row of the cases table, e.g.
``parameters.nmann_scale = 1.1`` or a ``kh`` profile by stretches,
``parameters.kh = [[0, 70], [17, 70], [19, 250]]``. With ``compare:
reference`` every case is compared with a reference run (:func:`compare`:
RMSE and maximum difference per variable and per section), and with
``observations`` with the **measurements** (step 11: the sheet ``summary``
puts the cases side by side).

A usual order: first levels (``nmann``, ``Sf``) without salinity
(``simulation.salinity: null`` is faster), then salinity (``kh``,
``inflow_mixing_alpha``) with the calibrated hydrodynamics. When a stage is
closed, its values go in the section ``parameters`` (step 7), so that the next
stage starts from the calibrated model.


Annex D. Common problems
------------------------

**"BARRIER wrote no valid output (return code 0)".** BARRIER ends with "Run
successfully end" and code 0 even when it could not read its configuration.
Open ``outputs/3_run/<case>/barrier_console.txt``. Typical causes:

- ``YAML parsing error: invalid node; first invalid key: "forcing"``: the
  section ``hydrodynamics.forcing`` must exist, even without tributaries
  (``forcing: {tributaries_file: ''}``). The same happens without
  ``hydrodynamics.initial_conditions`` (``initial_conditions: {type: calm}``).
  :func:`new_base_case` writes both.
- A header line without ``;`` in an input series: BARRIER stops instead of
  reading it as (0, 0). Write the files with :func:`write_csv` /
  :func:`write_series`.

**The tide does not enter the channel** (the level changes only at the
boundary sections, "Total computation time: 0.00 s"): the TVD limiter is
disabled, which is BARRIER's default (:func:`new_base_case` enables it). Set
``hydrodynamics.tvd_limiter.enabled: true``. ``prepare`` warns about it
(``Warning: hydrodynamics.tvd_limiter.enabled is not true … (cases: …)``).

**A salinity series at a boundary has no effect** (the salinity there stays
at one value): the BARRIER build is older than the commit ``994d6db``, which
added the reader of ``transport.salinity.boundary_conditions.*.file``. Those
builds read the name and ignore the file without a warning, and use ``value``
(the mean of the series when the workflow writes it). Use a newer build, or a
constant.

**"…boundary_conditions.<end>.type is free / reflective / missing / not a
type of BARRIER"** (a warning of ``prepare`` or ``base``), or water entering or
leaving an end without control: the type of that end is not ``discharge`` nor
``elevation``. BARRIER takes a missing or unknown type (a typo, ``level``) as
``free``, which imposes nothing, and from the commit ``e5166cb`` on it says so
on the screen too. Choose the condition of each end in ``simulation`` (step 7)
and do not set the type through ``config``.

**A level upstream or a discharge at the mouth gives nonsense** (water that
appears or vanishes at the upstream end, a mouth that dries and empties the
estuary, or a mouth that ignores its discharge): the BARRIER build is older
than the commit ``6703828``. Before it, a level upstream took its discharge
from Manning with the bed slope instead of the flow, and a discharge at the
mouth was read as ``free`` without a warning (a ``reflective`` one dried the
mouth). Use a newer build.

**The salt does not change the flow**: ``transport.salinity.beta`` is 0,
BARRIER's default (the salt is a passive tracer). :func:`new_base_case` sets
0.00076 1/psu.

**"BARRIER could not be started (Exec format error)"**: the executable was
built for another system (e.g. a Linux build from WSL on macOS). The case is
marked as failed and ``run`` goes on with the next one. Give one path per
computer in ``executable`` (list) or set ``BARRIER_EXE``.

**"BARRIER … executable not found (tried …)"**: neither ``BARRIER_EXE``,
``executable`` nor ``barrier`` on the ``PATH`` exist; the message lists the
paths tried. ``BARRIER_EXE=… does not exist``: the variable points to a wrong
path.

**"has NaN from t = … h on (the solution blew up)"**: lower
``courant_number``, enable ``dry_bed`` if sections dry out, check the geometry
(:func:`check_cross_sections`) and abrupt changes of ``nmann``/``kh`` (smooth
them with ``sigma``).

**"output is damaged (some time steps cannot be read)"**: the NetCDF was
written in a synced folder (Synology, OneDrive) or on ``/mnt/c`` from WSL. Set
``work_dir: true`` in the project file.

**Results change by decimetres after editing an input "without changing
anything"**: a table was rounded on the way (Excel, ``float_format``).
:func:`read_csv` / :func:`write_csv` keep every digit; do not round the
geometry.

**The n BARRIER uses is not the one of** ``along_channel_data``:
``manning_eta`` and ``murillo_condition`` change it (`Annex C. Key parameters
and calibration`_). With BARRIER builds older than the commit ``54fae65``,
``manning_eta: true`` gives n × 1.2 in every section deeper than 1 m.

**A new column of** ``along_channel_data`` **has no effect, or changes the
wrong parameter**: BARRIER reads that file **by position**
(``x, z, nmann, xutm, yutm, AngMd, AngMi, beta, Sf, kh``), not by name. Adding
``kh`` to a file without ``Sf`` puts Kh in the place of ``Sf``. Keep every
column in that order.

**The banks are in the wrong place**: BARRIER places them at
``xutm + |xl|·cos(AngMi)`` (left bank looking downstream): the axis must run
inside the channel (step 4).

**A section has twice (or half) the area it has in the DEM**: the tables
are smoothed along the channel (``smooth``, step 6). The smoothing shares the
area of a marsh or floodplain, taken by the one section that crosses its
entrance, with the sections around it, and keeps the volume of each reach
(within 1 % in the Guadalquivir, while single sections doubled). Nothing to
fix unless a place needs its own area: then a smaller ``smooth``.

**The tide (or the discharge) arrives hours or days early or late**: the
series is in seconds and they count from another day than ``start``
(``Warning: simulation.tide: … has no dates``). Seconds have no day: write the
series with dates. A ``tides.csv`` of another BARRIER case is read right if it
stays next to its ``config.yaml`` (its seconds count from that case's
``run.start_date``); copied alone, it loses that date.

**The interpolation of the geometry jumps between depths**: the cross-section
tables are not monotonic. :func:`check_cross_sections` lists the violations,
:func:`fix_cross_sections` corrects them.

**A case is run again although "nothing changed"**: its row, the base case or a
replacement file (``files.*``) changed; ``prepare`` prints why. Cases removed
from the list keep their folders until you delete them.


Annex E. Coupling
-----------------

BARRIER is not coupled online with other models of the repository. The links
are through files:

- **Upstream of BARRIER (forcings).** Tide at the mouth from
  :doc:`environmentaltools.spectral <../spectral>` (harmonic analysis of a gauge or a global
  tide model), ocean salinity or sea level from Copernicus Marine
  (:doc:`environmentaltools.download <../download>`), discharges and tributaries from
  gauging data. All of them go through :func:`write_series` /
  :func:`write_tributaries`, which handle the time reference.
- **Downstream of BARRIER (results for other analyses).** Series at points
  (``timeseries.xlsx`` or :func:`extract_points`) for intakes, ecology or
  statistics (:doc:`environmentaltools.temporal <../temporal>`); the bank positions in UTM
  (``xl_utm_*``, ``xr_utm_*``) to draw flooded widths on a map.
- **In time.** ``run.continue_simulation`` and ``run.continue_netcdf_path``
  start a run from the last state of a previous output (hot start), e.g. to
  chain a spin-up period and the period of analysis.
- **With 2-D models.** There is no automatic link with SWAN, Delft3D or COPLA.
  A 2-D model of the mouth can provide the level series at the downstream
  boundary, written with :func:`write_series`.


Annex F. The workflow from Python
---------------------------------

Every step is a function; the project file is the same::

    from environmentaltools.models import barrier

    barrier.new_project("my_estuary")                  # step 5
    project = barrier.load_project("my_estuary/barrier.yaml")
    barrier.prepare_base(project)                      # steps 6 and 7 (base)
    barrier.prepare(project)                           # steps 8 and 9 (prepare)
    barrier.run(project)                               # step 10 (run)
    barrier.postprocess(project)                       # step 11 (postprocess)

The pieces are functions too: :func:`build_geometry`,
:func:`prismatic_geometry` and :func:`geometry_from_files` (step 6),
:func:`apply_parameters` and :func:`new_base_case` (step 7),
:func:`create_case` and :func:`run_case` (one case outside a project).

**Minimal example.** A 20 km rectangular channel, 300 m wide and 5 m deep,
with an M2 tide of 1 m at the mouth, 50 m³/s from upstream and ocean salinity
36 psu. Two cases: the base case and Manning n × 1.2, compared with each
other. It writes everything from code (the geometry with
:func:`prismatic_geometry`, the ``config.yaml`` and the series with
:func:`new_base_case`, the project file) and runs the whole workflow in a few
seconds:

.. literalinclude:: barrier_files/minimal_example.py
   :language: python

Expected result: both cases run and the last line prints the table of the
analysis, with every output ``done``.

**Validation of the module.** The tests (``tests/test_models_barrier.py``) do
not need BARRIER: they check the CSV round trip, the profiles of section
parameters, the creation and update of cases, the cases table, the readers,
the comparison and the figures (the run is replaced by a fake executable). The
module was also validated against the Guadalquivir calibration of M. Cobos
(2026-02-26, 806 sections): :func:`fix_cross_sections` reproduces his corrected
geometry (maximum difference 1e-12), :func:`extract_points` and :func:`compare`
reproduce the series and RMSE of the project scripts, and a case written by
:func:`create_case` gives bit-identical BARRIER v0.13 results. The geometry
from a DEM: a trapezoidal channel gives the exact ``A``, ``B`` and ``P``; with
the raster and the section lines of the Guadalquivir (806 sections) it
reproduces its geometry exactly (all 262 292 rows) and its smoothed geometry
to 1e-10; a geometry built from a synthetic DEM of a 20 km S-shaped channel
runs in BARRIER with the tide entering the whole channel.


Annex G. Every option of config.yaml
------------------------------------

Every key BARRIER reads from its ``config.yaml``, as in BARRIER ``d8d37a2``
(branch ``fix/config-options``, December 2026, which contains every earlier
branch), taken from ``src/yaml_reader.cpp`` and the code that uses each key;
the hydrodynamic boundary conditions as in ``e5166cb`` (branch
``fix/upstream-elevation``, on top of it), where they were corrected.
The keys of salinity and hydrodynamics were also checked with runs (an
idealised channel and the Guadalquivir 2008 base case); those of temperature
only in the code. The workflow writes the usual ones
(:func:`new_base_case`); any other goes under ``config`` of the sections
``simulation`` and ``parameters`` or in a ``config.<path>`` column of the cases
table.

A key BARRIER does not know is ignored without a warning (a typo included).
The keys that are read but have no effect say so on the screen (in
``barrier_console.txt``). Paths are relative to the ``config.yaml``; an empty
value or ``null`` is no file.

**run**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``name``
     - —
     - Name of the output: ``<name>_barrier_sim_….nc`` and ``<name>.log``
     - The workflow gives the name of the case
   * - ``start_date``
     - —
     - Start of the run
     - Required, as ``YYYY-MM-DDTHH:MM:SS``: a date without the time is
       ignored without a warning, and the run then stops (``end_date requires
       start_date``)
   * - ``end_date`` or ``duration``
     - —
     - End of the run, as ``start_date``; or its length in s
     - One of the two is required; with both, ``duration`` is used
   * - ``timestep``
     - —
     - Interval between outputs (s)
     - Required (without it BARRIER fails). It is also the longest
       computational step
   * - ``output_variables``
     - —
     - Variables written: a list (`Annex B. The outputs`_) or ``full``
       (``A, Ap, Ac, Q, Qp, Qc, Rh, B, eta, level, rho, U, c, S, T, Qb, Qs,
       Qt, xl, xr, xl_utm_x, xl_utm_y, xr_utm_x, xr_utm_y, n, Kh``)
     - Without it the run writes no variable of ``(time, x)``; ``n``, ``Sf``
       and ``Kh`` are written always
   * - ``log_level``
     - 0
     - 0: no log file; 1: hourly statistics and warnings; 2: detailed
       diagnostics; 3: every time step in the NetCDF
     - 3 is very slow and BARRIER waits 5 s before starting
   * - ``continue_simulation``, ``continue_netcdf_path``
     - false, —
     - Start from the last state of a previous output (hot start)
     - Not checked with a run

**geometry**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``along_channel_file``
     - —
     - One row per section (`Annex A. BARRIER files`_)
     - Required; read by position
   * - ``cross_sections_file``
     - —
     - The tables of each section against the depth
     - Required

**hydrodynamics**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``initial_conditions.type``
     - —
     - ``calm``: water at rest at 0 m. ``elevation``: water at 0 m with the
       discharge of uniform flow (Manning and the bed slope)
     - Required (without it the configuration is not read and BARRIER ends
       with code 0). ``flow`` does not work: the initial discharge is 0, the
       run blows up (BARRIER warns). ``elevation`` runs, not validated
   * - ``boundary_conditions.upstream.type``
     - ``free``
     - ``discharge`` (the series of ``file``, m³/s) or ``elevation`` (the
       level of ``file``, m; the discharge is what the flow gives)
     - The only two that work (``elevation`` from ``02f8532``). The workflow
       writes the one of ``simulation`` (step 7). ``free`` (also a missing or
       unknown type) imposes nothing; ``reflective`` is a discharge of 0: use
       ``discharge``
   * - ``boundary_conditions.downstream.type``
     - ``free``
     - ``elevation`` (the level of ``file``: the tide) or ``discharge`` (the
       series of ``file``, m³/s; the level is what the flow gives)
     - The only two that work (``discharge`` from ``6703828``; before, read as
       ``free``). ``free`` imposes nothing; ``reflective`` is the constant
       discharge ``value`` (before ``6703828``, with 0, it dried the mouth):
       use ``discharge``
   * - ``boundary_conditions.*.file``
     - —
     - The series (s since ``start_date``, value)
     - ``value`` is read only by ``reflective``
   * - ``forcing.tributaries_file``
     - —
     - Tributaries (:func:`write_tributaries`); also ``lateral_inflows``
     - The section ``forcing`` is required, even empty. No tributaries: ``''``; an empty key or ``null`` is read
       by BARRIER before ``bb98e6a`` as a file called ``null`` (``cannot open …/null`` on the screen; it goes on
       without tributaries)
   * - ``courant_number``
     - automatic
     - Courant number of the computational step
     - Largest: 0.6 ``minmod``, ``vanleer``, ``vanalbada``; 0.4 ``roe``; 0.9
       without TVD (a larger one is lowered, with a warning). Without it,
       0.9 × a safe value: 0.225 with ``minmod``
   * - ``tvd_limiter.enabled``
     - false
     - TVD scheme
     - Keep it ``true``: without it the interior of the channel is not
       computed
   * - ``tvd_limiter.method``
     - —
     - ``minmod``, ``roe`` (Superbee), ``vanleer`` or ``vanalbada``
     - Give it: without it (or unknown) no limiter function is applied
       (BARRIER warns)
   * - ``tvd_limiter.transport_method``
     - as ``method``
     - Limiter of salinity and temperature; ``none``/``upwind``: first order
     -
   * - ``tvd_limiter.psi_formula``, ``.delta``
     - ``tseng``, 0
     - Entropy fix: ``tseng`` or ``garcia_navarro`` (constant ``delta``)
     - ``delta`` is used only with ``garcia_navarro``
   * - ``dry_bed``
     - false
     - Wetting and drying of the sections
     - Adds ``_DRY`` to the name of the output
   * - ``lateral_storage``
     - false
     - Uses the column ``Sf`` (also ``{enabled: true}``)
     - Without it ``Sf`` is ignored
   * - ``manning_eta``
     - false
     - n × 1.0 (level at 0 m or below) to 1.2 (1 m above 0 or more)
     - Before ``54fae65``: × 1.2 in any section deeper than 1 m (`Annex C. Key
       parameters and calibration`_)
   * - ``murillo_condition``
     - false
     - Lowers n where it exceeds the stability limit
       n\ :sub:`crit` = 0.6·√(2 Rh\ :sup:`2/3` / (g Δx))
     - Says at the end where and how much. Before ``f7eae93`` the lowest n of
       the run was kept
   * - ``source_term_balance``
     - false
     - Bed slope and friction averaged with the neighbour section (upwind)
       instead of local values
     -
   * - ``surface_gradient_method``
     - false
     - TVD decomposition with the gradient of the free surface instead of the
       area
     - BARRIER warns that it may oscillate where the geometry changes abruptly
   * - ``conservative_upstream``
     - false
     - Discharge boundary that conserves the mass (area by continuity, no TVD
       flux next to the boundaries)
     - From ``ed3c07b``
   * - ``beta_coefficient``
     - false
     - No effect (BARRIER warns)
     - The momentum coefficient β is the column ``beta``

**transport.salinity**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``enabled``
     - false
     - Salinity transport
     - The salinity starts at 0 everywhere: spin-up
   * - ``dispersion_kh``
     - 0
     - Longitudinal dispersion Kh (m²/s) where ``along_channel_data.csv`` has
       no ``kh``
     - The workflow: 100
   * - ``beta``
     - 0
     - Haline contraction (1/psu): the density grows with the salinity
     - With 0 the salt does not change the flow. The workflow: 0.00076
   * - ``baroclinic``
     - true
     - Baroclinic term (density gradient) in the momentum equation
     - ``false``: the same as ``beta: 0``. From ``40827cf`` (before, no
       effect)
   * - ``boundary_conditions.upstream`` / ``.downstream``: ``value``, ``file``
     - 0, —
     - Salinity (psu) that enters with inflow: a constant or a series (s since
       ``start_date``, psu). With outflow the salinity leaves as it is
     - ``file`` from ``994d6db``. The salinity of the run is bounded by the
       highest sea salinity (from ``a35706b``)
   * - ``boundary_conditions.downstream.inflow_mixing_alpha``
     - 1
     - Salinity entering on the flood: α·S\ :sub:`sea` + (1 − α)·S\ :sub:`interior`
     - Between 0 and 1
   * - ``boundary_conditions.*.type``
     - —
     - No effect (BARRIER warns)
     - The boundary always behaves as described above
   * - ``kh_discharge_exponent`` (m), ``kh_reference_discharge`` (Q\ :sub:`ref`),
       ``kh_discharge_window_hours``, ``kh_discharge_max``
     - 0, 0, 168, 0
     - Kh(x, t) = Kh(x)·(Q\ :sub:`m`/Q\ :sub:`ref`)\ :sup:`m`, Q\ :sub:`m` the
       mean upstream discharge over the window, capped at
       ``kh_discharge_max`` (0: no cap)
     - Off with ``m = 0``. From ``bb0524d`` and ``bd35834``
   * - ``initial_file``
     - —
     - Read but not used (BARRIER warns)
     - A warm start: ``run.continue_simulation``

**transport.temperature** (from the code, not checked with runs)

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``enabled``
     - false
     - ``true``: temperature transport; ``given``: the temperature of
       ``given_file`` (or ``file``) imposed, not transported
     -
   * - ``dispersion_kh``, ``beta``
     - 0, 0
     - Thermal dispersion (m²/s); thermal expansion (1/°C)
     -
   * - ``boundary_conditions.upstream.type``
     - 0
     - 0 free; 1 constant (``value``); 2 series (``file``); 3 0-D reservoir
       model (``file``, ``offset_beta``: inflow temperature = air + offset,
       ``inflow_water_effect_kQ``)
     - ``atmospheric_exchange_kA``: no effect (BARRIER warns)
   * - ``boundary_conditions.downstream``: ``type``, ``value``, ``file``
     - 0, 0, —
     - As upstream
     -
   * - ``heat_flux.heat_flux_file``
     - —
     - Meteorological forcing of the surface heat flux
     -
   * - ``heat_flux.cs``, ``.cl``
     - 1.3e-3, 1.3e-3
     - Bulk coefficients of sensible and latent heat
     -
   * - ``heat_flux.latitude``, ``.cloud_cover``
     - 36.5, 0.2
     - For the radiation (degrees N; fraction of sky)
     -
   * - ``heat_flux.reservoir_depth``
     - 5
     - Depth of the 0-D reservoir model (m)
     -
   * - ``heat_flux.calculate_rh_from_temperature``
     - false
     - Relative humidity from the temperature (FAO-56)
     -
   * - ``initial_file``
     - —
     - Read but not used (BARRIER warns)
     -

**transport.sediment and transport.density**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``sediment.enabled``, ``.properties_file``, ``.equation``
     - false, —, 0
     - Not computed in this version: ``Qb``, ``Qs`` and ``Qt`` stay 0
       (BARRIER warns)
     - The routine of the module is not called
   * - ``density.enabled``
     - false
     - No effect (BARRIER warns): the density follows the salinity and the
       temperature
     - Before ``10c1541``, ``true`` crashed without a sediment file

**smoothing**

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Key
     - Default
     - What it does
     - Notes
   * - ``bathymetry.enabled``, ``.num_passes``, ``.alpha``
     - false, 1, 0.25
     - Smooths the bed of the sections once, before the run
     - The workflow smooths the tables instead (``geometry.smooth``)
   * - ``regularization.enabled``, ``.num_passes``, ``.alpha``
     - false, 1, 0.25
     - Smooths the solution after every step
     - Without it BARRIER still smooths the steps it judges extreme (marked
       ``*`` in the log)

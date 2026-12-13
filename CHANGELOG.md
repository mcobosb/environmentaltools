# Changelog

All relevant project updates are documented here:

## [Unreleased]
### Added
- `models.swan`: `run_dir: temp` (or `true`): SWAN runs in a folder of the system temporary folder, local in any computer, the same for a project every time (`swan_<project>_<fingerprint of results_dir>`), as `work_dir: true` of `models.barrier`; for projects whose results are in a synced folder (Synology, OneDrive), where SWAN should not write while it runs. `SwanConfig.run_dir` (potinar)
- `download.emodnet.bathymetry`: the EMODnet Bathymetry DTM (~115 m) in a box, from its web coverage service in tiles of `tile_deg` (default 1°; larger requests are refused) with retries (the service answers 502 now and then), joined on one regular grid and written as a NetCDF (`elevation`, m, positive up); skips what is already downloaded and never leaves a half-written file. Checked with Granada–Almería (3 tiles, 672 × 2400 cells, 71 % sea, as the Mediterranean wave reanalysis in the same box) (potinar)
- `download.copernicus`: Copernicus Marine and the Climate Data Store in the same way, with four functions: `marine` (a subset of any Copernicus Marine dataset, gridded or in situ with `platforms`; a number in `lon`/`lat` takes the nearest grid point, a pair a box), `marine_files` (whole files, e.g. the record of a buoy in the `history` part of the In Situ TAC), `cds` (any CDS dataset from its request, optionally one request per year with `split="year"`; zip files extracted) and `read_insitu` (a file of the In Situ TAC as a time series, keeping only good quality flags of the value and its time, and leaving out the instants whose position is flagged bad (3, 4; `check_position`, e.g. a moored buoy towed to port; a missing or unchecked position, 9 or 0, is kept); the depth with most data). All of them skip what is already downloaded, write to a temporary name and rename it at the end, and raise the error of a failed download. Checked with the Cabo de Gata buoy (6100198) and the Mediterranean wave reanalysis at the nearest point (1998–2026) (potinar)
- `models.swan`: mode `observations` of the analysis (block 4), to calibrate with buoys: the model series at the output points against observed series, station by station and variant by variant, with the same two tables as the mode of `models.barrier` (`file`: time and one column per station; `stations`: name, variable, point). The model series comes from the cases with a date (`states: time`), each point on its finest grid, or from `model_series`, a table like `points.xlsx` made outside (e.g. the series rebuilt from representative states with `temporal.reconstruction`); each model instant takes the closest observation within `max_lag_minutes`. Writes `observations/observations.xlsx` (sheet `summary`, the variants side by side: pairs, bias, RMSE, scatter index, correlation; `metrics`; `pairs`) and `observations/<variant>.png` (the observed series with the model on it, and model against observed). `compare_observations`, `model_series`, `read_observations`; guide, step 11 (potinar)
- `temporal.error_metrics`: agreement between a model and observations at the same instants (pairs, means, bias, RMSE, scatter index, correlation), for any model; directions with `circular=True` (differences in (−180, 180], circular means) (potinar)
- `models.swan`: mode `compare` of the analysis (block 4, section `compare`): every active variant against `reference` (and the `pairs`), sea state by sea state and point by point, each point on the finest grid where it has a result (`compare_variants`, `compare_pairs`): `compare/<a>_vs_<b>.xlsx` (sheet `summary`: per point and quantity, the largest difference and its state, the mean and the largest relative difference; sheet `cases`), `compare/<a>_vs_<b>.png` (a against b with the 1:1 line, `plot_compare`) and, for the states of `compare: maps`, maps of the difference (`plot_compare_maps`; `plot_map(minus=…)`). Directions are compared in (−180, 180]. Checked with the 13 variants of annex G (the same differences as computed by hand) and example E01 (`komen1` against `base`) (potinar)
- `models.swan`: sea states with a date (`states: time`, the column of dates): every state is an instant of a series, so the results at the points form a time series (column `time` of `points.xlsx` and `read_points`); without `id` the states are named after their date (`20210110T0300`), so the case folders sort in time; repeated dates are an error. To run every hour of a short series (a storm) as it is. Projects without dates do not change (their cases are kept). Guide: steps 4 and 8; project template (potinar)
- `models.swan.plot_states`: the sea states as SWAN will read them (Hs against Tp, and roses of the wave direction with Hs and of the wind direction with its speed, nautical), drawn by `prepare` as `cases/states.png` next to `cases_overview.xlsx` to check the table before running (a table in another convention of direction, or with its columns swapped, shows up there; SWAN computes with whatever it is given), as `forcings.png` in BARRIER. Guide: step 9 (potinar)
- `models.swan.check_config` and a warning of `prepare` when `physics.breaking` is removed (`off` in the variants table, `null` in the project file): SWAN then still breaks the waves with its default, the same as the module's `BREAK CON 1.00 0.73` (checked with SWAN 41.51, bit for bit); only `OFF BREAKING` switches it off (`Warning: physics.breaking is removed, but SWAN still breaks the waves… (variants: no_breaking)`) (potinar)
- SWAN guide, annex G: every key of `swan.yaml` that becomes a SWAN command (`set`, `spectral_grid`, `grids`, `boundary_spectrum` and the states, `physics`, `numerics`, `outputs`), with the command written, what SWAN 41.51 does without it (from its source code) and notes, checked with runs of the idealised beach (one variant per change). Among them: removing `physics.breaking` does not switch breaking off (SWAN's default is the same; `OFF BREAKING` does it), `FRIC JON` without a value is 0.038 in SWAN 41.51, without `GEN3` the wind input is Westhuysen's, `LIM 10 1` and `NUM DIR` are SWAN's own values, `NUM ACCUR` is a looser criterion than SWAN's default `STOPC`, and `MAXERR=2` lets SWAN run in spite of errors of level 2 (potinar)
- `models.barrier.build_geometry` warns when the bed of a section is in another channel: new column `bed_ridge` of the geometry report (`bed_ridge`: the highest ground between the bed and the axis, above the ground at the axis) and a warning above `BED_RIDGE_WARNING` (1 m) that asks for `bed_half_width`; `geometry_zoom.png` draws those reaches first. Checked with the Guadalquivir (task 09): without `bed_half_width` it flags the two sections at km 95.8–96.0, whose bed fell 3 km away behind +10.5 m of ground (14.2 m above the axis); the rest stay below 0.6 m; with `bed_half_width: 300` there is no warning and the tables are the same bit for bit (potinar)
- BARRIER guide, annex G: every key of BARRIER's `config.yaml` with its default, what it does and its notes, as in BARRIER `d8d37a2` (branch `fix/config-options`), taken from its code and, for hydrodynamics and salinity, checked with runs (keys that are required, keys without effect, `flow` start that blows up, Courant limits); the guide, `config_template.yaml` and `new_base_case` point to it instead of `src/yaml_reader.cpp` (potinar)
- `models.barrier.check_config` (and so `prepare` and `new_base_case`) warns when `hydrodynamics.courant_number` is above the maximum of the TVD limiter (`COURANT_MAX`: 0.6 minmod, vanleer, vanalbada; 0.4 roe; 0.9 without TVD), which BARRIER lowers to that maximum and, before its commit `bf0ce7d`, said only in its log file (potinar)
- `models.barrier.plot_geometry_zoom`: each section drawn whole in grey (to the top of its table) under its wet line at `check_level` in blue, so that a short blue line is not taken for a short section; the reaches are chosen by the warnings only when these are not common (≤ 10 % of the sections; open ends in wide marshes put all four reaches together) (potinar)
- `models.barrier`: the project template lists every option of each geometry type (`prismatic`, `dem`, `files`, one block each) and of `simulation`, required ones marked `(*)` and the rest with their default; a test checks that they match the arguments of `prismatic_geometry`, `build_geometry`, `geometry_from_files` and `new_base_case` (potinar)
- `models.barrier`: figures to check each part of the base case before running (step `base`): `geometry.png` draws the DEM along the line of the example sections under their table; new `geometry_zoom.png` (`plot_geometry_zoom`): four reaches of 3 km in detail (DEM, axis and sections), first those with warnings (crossing sections, open ends); new `simulation.png` (`plot_boundaries`): the boundary series as BARRIER will read them (level at the mouth, discharge, sea and river salinity) over the period of the run (potinar)
- `models.barrier`: salinity at the boundaries as a constant or a series, like the tide and the discharge: `simulation.salinity` (sea, at the mouth) and the new `simulation.river_salinity` (river water upstream, before fixed at 0) take a number or a csv (`new_base_case(salinity=…, river_salinity=…)` a number or a Series), written as `mouth_salinity.csv` / `river_salinity.csv` with `value` = the mean. A series needs BARRIER from the commit `994d6db` on (older builds ignore it without a warning: checked, they keep the mean), as told in the guide and the templates (potinar)
- `models.barrier`: the geometry and the calibration parameters apart. New section `parameters` of the project file (`prepare_parameters`, `apply_parameters`): Manning n, Kh, Sf and β, each one a number or a profile in km to the mouth (`points`, `steps`, `file` read exactly with `read_profile`, `sigma`), and `config` for calibrated options of BARRIER's `config.yaml` (merged into the simulation); together with the geometry it writes `along_channel_data.csv` in BARRIER's order, and changing a parameter does not build the geometry again. The section `geometry` now gives only the shape and position of the channel (`cross-sections.csv` and `base_report_dir/sections.csv`, `GEOMETRY_COLUMNS`; `nmann` and `kh` there are an error) and takes `type: files` (`geometry_from_files`) for a geometry built elsewhere, as it is. The base case can then be the calibrated model and the cases changes of it. Checked with the Guadalquivir: the geometry of `nmma2021_026` and the parameters of `sal2008_023` give back its `along_channel_data.csv` and `cross-sections.csv` bit for bit (potinar)
- `models.swan`: command `python -m environmentaltools.models.swan inspect swan.yaml` (step 6 of the guide): `grids.png` and `grids_stretches.xlsx` next to the project file to choose the boundaries and, once they are written, `grids_boundaries.png`; `inspect_grids` leaves out the sides of nested grids (their parent forces them); `plot_grids` draws every kind of boundary (before, only `segment_ij`: a `side: S` was not drawn), in km, with the figure sized to the grids; `models.common.Grid.compass_side`: the side forced by SWAN's `BOUN SIDE`, as in `swanpre2.ftn` (the side whose outward normal is closest to the direction, with `SET NOR`) (potinar)
- `models.swan`: `prepare` and `inspect_grids` warn when nodes of a grid are outside the bathymetry points (`Warning: grid 'outer': 528 of 4521 nodes (11.7 %) are outside the bathymetry points and took the depth of the nearest point…`); before, they took the nearest depth silently; `models.common.Grid.set_depth_from_points` counts them (`filled_nodes`) and `Grid.bathymetry_warning` writes the warning (potinar)
- `models.swan.map_cases`: in `postprocess: maps: cases`, a state without variant (e.g. `storm`) stands for that state in every active variant (`base/storm`, `komen1/storm`…); before, with variants, it gave "no result". Example E01 uses it (potinar)
- SWAN user guide in the docs (`docs/models/swan.rst`), in the four blocks of the workflow: limitations, how to compile SWAN (macOS, Linux/WSL) or get it (Windows), grids and nesting, boundaries, physics and numerics, outputs and units, cases and variants, calibration parameters, runs, postprocessing, coupling, validation, a minimal example run with SWAN 41.51 and common problems; SWAN summary of `docs/models.rst` in the four blocks, with every function it mentions in the reference (potinar)
- `models.swan.new_project` and command `python -m environmentaltools.models.swan new <folder>`: a project folder with `swan.yaml` and `inputs/` (bathymetry, sea states, output points); as it comes, the project template models an idealised straight beach and runs (outer grid forced offshore, nested inner grid, three sea states, a cross-shore profile of points; checked with SWAN 41.51); `models.swan.planar_beach`: xyz bathymetry of a straight beach with a constant slope (potinar)
- `models.barrier.new_project` and command `python -m environmentaltools.models.barrier new <folder>`: a project folder with `barrier.yaml` and `inputs/`; the project template (`barrier_template.yaml`) is organised in the four blocks of the workflow (the model, the cases, the runs, the analysis) and, as it comes, models an idealised channel that runs (potinar)
- `models.barrier.new_base_case`: starter base case, separate from the geometry: a commented `config.yaml` (`config_template.yaml`) with the settings BARRIER needs and does not check (`initial_conditions`, `forcing`, TVD limiter, wetting and drying, `transport.salinity.beta` so that the salt changes the density: BARRIER's default is 0) and the boundary series (tide at the mouth and discharge upstream from a series, a constant or a synthetic tide, `harmonic_tide`; optional salinity); `config` merges any other option of BARRIER; checked with BARRIER on idealised channels and on the Guadalquivir geometry. The minimal example of the guide uses it (results change slightly: Courant 0.3 instead of 0.5, fresh water fixed upstream and density depending on the salinity) (potinar)
- `models.barrier`: the base case from the project file, step `base` of the command line (`prepare_base`, also first in `all`) with two optional sections: `geometry` (`type: dem` or `prismatic` and the arguments of `build_geometry` / `prismatic_geometry`; `prepare_geometry`) and `simulation` (the arguments of `new_base_case`, series from files with `read_series`, `config` for any other option of BARRIER; `prepare_simulation`). Each section owns its files of the base case and writes them again only when the section or its input files change or they were edited by hand (a copy is kept in `base_report_dir/edited`); `geometry.png`, `geometry_report.xlsx` and the signatures go to `base_report_dir` (potinar)
- `models.barrier.prismatic_geometry`: geometry of an idealised channel without a DEM (rectangular or trapezoidal sections with analytic tables; bottom width, side slope and bed constant or along the channel, optional exponential convergence of the width); the minimal example of the guide uses it (same tables and results as before) (potinar)
- `models.barrier.build_geometry`: `cross-sections.csv` and `along_channel_data.csv` from a DEM (raster or xyz points) and a channel axis given by the user: sections every `dx` normal to the (smoothed) axis with BARRIER's bank angles, tables per level with the wet part connected to the bed, optional smoothing along the channel and copy of the last sections, report and warnings (open sections, crossing sections, jumps of area, beds above 0 m) and `plot_geometry`; the steps are also functions (`section_lines`, `sample_profiles`, `section_table`, `smooth_sections`…). Method of the Guadalquivir geometry (tasks 04 and 06 of PRO-2025_P_BARRIER_GUADALQUIVIR), whose tables it reproduces exactly (potinar)
- new `models` module: `models.common` (Delft3D/regular grids, process execution) and `models.swan` (YAML-driven SWAN projects: grids, nesting, batch cases and variants, resumable runner, readers of tables/spectra/PRINT, plots) (potinar)
- `models.delft3d` (raw outputs, NEFIS `.dat` extraction, grid and wave field plots), `models.cshore`, `models.coastalme` and `models.swan_copla` (SWAN → COPLA → Kobayashi workflow) (potinar)
- `processes.kobayashi_transport`: Kobayashi et al. (2008) transport as a pure function of the 2-D fields, following the implementation of CSHORE (`SEDTRA`, oblique waves) in a frame aligned with the local waves (potinar)
- `models.swan` follows the workflow of `models.barrier`: `prepare` builds every case in memory and only writes what changed (a changed sea state or variant updates its cases, changed grids or points update all of them; their results become pending), writes `cases_overview.xlsx` (cases with their status, variants side by side) and keeps the results when `overwrite` rewrites identical cases; variants in an Excel/csv table (`variants_file`: one row per variant, dotted columns such as `physics.wcap`, `off` removes a command); `states: sheet`; `postprocess` writes `points.xlsx`, `convergence.xlsx` and map figures of chosen cases, only when there are new results; command line `python -m environmentaltools.models.swan {prepare,run,postprocess,all} swan.yaml`; the executable can be a list of candidates and `SWAN_EXE` takes precedence; example `models - E01 - swan_workflow` (potinar)
- `models.swan`: `run` only runs the cases of the active variants; `variants=` / `--variant NAME` runs those of some variants (potinar)
- `models.swan`: `active_variants` chooses which variants are prepared and run, and the cases of each variant go in their own folder (`<variant>/<state>`, before `<state>_<variant>`); the SWAN run number of a case is the row of its state, so switching a variant on or off does not change the cases of the others; without variants nothing changes (potinar)
- `swan.inspect_grids` and `Grid.boundary_stretches`: before writing the boundaries of a project, a figure of the grids and a table of the stretches of water along their sides (side, `segment_ij`, depths, length), read from the project file even without boundaries (potinar)
- `models.common.tables` (tables of changes, Excel output, fingerprints) and `models.common.resolve_executable`, shared by the model workflows (potinar)
- `models.barrier`: cases in an Excel/csv table (`cases_file`: one row per case, one column per change of the base case written with dots, e.g. `along_channel.nmann.scale`, `hydrodynamics.courant_number`, `files.tides.csv`; empty cell = base case); `prepare` creates the table with examples and a legend when it is missing; `read_cases_table`, `write_cases_table`, `cases_to_table` (potinar)
- `models.barrier` workflow driven by one project file for any channel: `prepare` detects cases changed in the list or a changed base case, creates them again and marks their result as pending, draws the section parameters of each case and writes `cases_overview.xlsx` (base case and cases side by side); `postprocess` processes only new results (series at points, figures, comparison with a reference case or NetCDF); command line `python -m environmentaltools.models.barrier {prepare,run,postprocess,all} barrier.yaml`; the executable can be a list of candidates (one per computer) and `work_dir: true` uses the system temporary folder; example `models - E02 - barrier_workflow` (potinar)
- "which model to use" guide in the docs and docstrings of `models` (potinar)
- `models.barrier.check_config` and a warning of `prepare` for the cases without the TVD limiter (`hydrodynamics.tvd_limiter.enabled`, off by default in BARRIER): without it BARRIER only changes the boundary sections and still ends without error (potinar)
- BARRIER user guide in the docs (`docs/models/barrier.rst`): limitations, executable, inputs and how to get them, cases and runs, calibration parameters, outputs and units, postprocessing, coupling, a minimal example run with BARRIER and common problems (potinar)
- `processes.bed_slope`: bed slope components on regular, rotated or curvilinear grids (potinar)
- `models.barrier`: BARRIER 1-D estuarine model for any channel: cases from a base case with config and along-channel parameter changes (constant, interpolated, stepwise, Gaussian-smoothed), boundary and tributary files, cross-section monotonicity check and fix, optional YAML project with variants, resumable runner, NetCDF reader with dates and distance to the mouth, series at points, tidal mean, comparison of runs and figures; validated against the Guadalquivir calibration of M. Cobos (potinar)

### Changed
- BARRIER guide, steps 1 and 2: the way on Windows (WSL: install it, Miniforge inside Ubuntu, work in the Linux home, `explorer.exe .` to see the outputs), the code in a folder instead of `git clone`, environmentaltools from a `.whl` file, and `BARRIER_EXE` saved in the conda environment; checked on WSL (Ubuntu) with steps 1 to 3 and the synthetic example (potinar)
- BARRIER and SWAN guides, step 4: a line that says that in the synthetic example this step is `make_inputs.py` (before, only the end of step 3 said so) (potinar)
- `models.swan`: what the steps write goes by default in `outputs/` next to `swan.yaml`, one folder per step in the order of the work, as in `models.barrier`: `outputs/1_inspect` (new key `inspect_dir`: the figures and table of `inspect`, before written next to `swan.yaml`, which in a project task meant `01_INPUTS/`), `outputs/2_prepare` (before `cases/`), `outputs/3_run` (before `results/`) and `outputs/4_postprocess` (before `postprocess/`). The run folder of `run` (`run_dir`) is by default `<results_dir>/_run` (before `_run/` next to the results) and is removed when its cases finish (before, the empty folders of the finished cases stayed); a failed case stays there. Every folder can still go anywhere; projects that write them keep their folders. Template, guide (step 3 shows the layout), example E01 and tests (potinar)
- `models.barrier`: what the steps write goes by default in `outputs/` next to `barrier.yaml`, one folder per step in the order of the work: `outputs/1_base/base_case` and `outputs/1_base/report` (step `base`; before `base_case/` and `base_report/`), `outputs/2_prepare` (before `cases/`), `outputs/3_run` (before `results/`) and `outputs/4_postprocess` (before `postprocess/`), so that what the user writes (`barrier.yaml`, `cases.xlsx`, `inputs/`) stays apart and `outputs/` can be deleted to start again. The keys are the same (`base_case`, `base_report_dir`, `cases_dir`, `results_dir`, `postprocess_dir`) and each folder can still go anywhere; projects that write them keep their folders. Template, guide (step 3 shows the layout), example E01 and tests (potinar)
- Examples of `models` numbered by model (`models.<model> - E<NN> - <name>`): `models - E02 - barrier_workflow` is now `models.barrier - E01 - workflow` (potinar)
- Example `models.barrier - E01 - synthetic_channel` replaces `models.barrier - E01 - workflow` (a script that needed a project of its own to run): a project folder that follows steps 4 to 12 of the BARRIER guide on a synthetic estuary, as a user would do it: `make_inputs.py` (step 4: a DEM raster of a straight channel 20 km long, its axis and an M2 tide with dates), `barrier.yaml` as it is after editing it (geometry from the DEM, Manning n, 14 days with salinity, one case `base_case`, series at three points; each section says its step; the executable in block 3) and a `README.md` with the command of each step and what to check in the files it writes (step 12: a new Manning n rewrites `along_channel_data.csv` and the case, not the geometry). Everything the steps write is ignored by git. Checked with BARRIER from scratch (a few seconds); the guide points to it after step 3 (potinar)
- Example `models.swan - E01 - synthetic_beach` replaces `models - E01 - swan_workflow`: a project folder that follows steps 4 to 12 of the SWAN guide on a straight beach with parallel depth contours and one oblique sea state (one case, default settings), as a user would do it: `make_inputs.py` (step 4, the data), `swan.yaml` as it is after editing it (each section says its step; the boundary copied from `grids_stretches.xlsx`; the executable in block 3), and a `README.md` with the command of each step and what to check in the files it writes (step 12: a changed sea state runs its case again). Everything the steps write is ignored by git. Checked with SWAN 41.51 from scratch (about 20 s); the guide points to it after step 3 (potinar)
- `copernicusmarine` (Copernicus Marine Toolbox) is now a dependency (`pyproject.toml`, extra `download`, `environment.yml`); `download.copernicus_marine_data` already used it without declaring it (potinar)
- `download.descargar_copernicus` and the download of `ProjectionDataConfig`/`ProjectionDownloader` are deprecated: they warn and call `download.copernicus.marine` / `download.copernicus.cds`; `descargar_copernicus` now raises the error of a failed download instead of printing it. `copernicus_cds_projections_and_hist_data` no longer imports cartopy and matplotlib until a map is drawn (potinar)
- `models.swan`: block 4 of the project file in modes, as in `models.barrier`: `convergence.xlsx` stays in `postprocess_dir` (always written), the tables and maps of every case move to the mode `extract` (`postprocess_dir/extract/points.xlsx`, `extract/maps/<case>.png`; new options `grids`, `format: csv` and `enabled`) and the variants are compared in the mode `compare`. The section `postprocess: maps:` of existing project files is read as `extract: maps:`, with a note and a `DeprecationWarning` (removed in 4.0); the first `postprocess` after this change writes everything in the new folders (potinar)
- SWAN guide: the check of step 3 and the expected result of the minimal example without figures of results (Hs and direction at the points), which depend on the SWAN build and version; they check now that every case ends `OK`, every grid converges without errors and the tables and the figure are written, as in the BARRIER guide (potinar)
- BARRIER guide: the check of step 3 and the expected result of the minimal example (annex F) without figures of results (RMSE, levels, salinity), which depend on the BARRIER build: the BARRIER of GitHub (v0.13.0) gives other figures than the corrected build they came from, and a right installation looked wrong. They check now that the workflow ends and writes its outputs (potinar)
- BARRIER guide (step 6 and annex D) and docstring of `models.barrier.smooth_sections`: what the smoothing of the tables does to single sections. It moves area from one section to its neighbours and keeps the volume of each reach, so one section can end up with twice or half its area in the DEM (a section that crosses the entrance of a marsh takes all of it); measured in the Guadalquivir (task 09, `smooth: 500`): single sections ×2.1 (mouth, 5 m) and ×0.64 (marsh entrance, 2 m), the volume of each reach within 1 % below 2 m and 5 m. No change in the code (potinar)
- `models.barrier`: `config_template.yaml` without the `type` of the salinity boundaries, which BARRIER does not use (a boundary takes its value or series with inflow and lets the salinity out with outflow; from the commit `d8d37a2` BARRIER warns about the key). Same output with the builds of November 2026 and with `fix/config-options` (checked bit for bit with the project of `new`) (potinar)
- `models.barrier`: `config_template.yaml` without `tvd_limiter.delta`, which BARRIER uses only with `psi_formula: garcia_navarro` (with `tseng` the output is identical with or without it, checked); the examples of `config` use `lateral_storage` instead of `manning_eta`. BARRIER guide: what `manning_eta`, `murillo_condition` and the maximum Courant number do, checked in the code of BARRIER and with runs of the Guadalquivir 2008 model, and how a model calibrated with the builds before the fixes of `fix/config-options` (`54fae65`, `f7eae93`) is reproduced: `manning_eta: false` and n × 1.2 (potinar)
- `models.barrier.plot_geometry` (`base_report/geometry.png`): the DEM is coloured from the lowest bed to the top level of the tables (higher ground saturates), blues below 0 m (the datum of the tide) and greens to browns above it, so that the channel and its banks stand out; before, the whole range of the raster (e.g. −150 to +550 m in the Guadalquivir) left the channel in one colour (potinar)
- `models.swan.postprocess` writes the tables again only when there are new results, the list of finished cases or the `outputs` section changed, and a map only when its case was run again or the `outputs` or `postprocess` sections changed, not with any change of the project file (e.g. block 3); the settings used are kept in `postprocess_dir/_settings_tables.json` and `_settings_maps.json` (the first `postprocess` after this change writes everything once more) (potinar)
- SWAN user guide (`docs/models/swan.rst`) rewritten as twelve steps from scratch, as the BARRIER one: compile SWAN, install and point to it, check with the idealised beach, prepare the data (outside the workflow, with a checklist per input: grids, bathymetry, sea states, points), describe the grids, check them and choose the boundaries, set the physics and the outputs, define, prepare, run and analyse the cases, and run again; the reference (command files, outputs, parameters, common problems, coupling, the workflow from Python) in annexes; the docstring of `models.barrier.build_geometry` no longer breaks the reference page (`|Δ ln A|` was read as a substitution) (potinar)
- `models.barrier.plot_geometry` (`base_report/geometry.png`): the plan view, at true scale, fills its panel: its height follows the shape of the channel and its limits widen to the panel, instead of a fixed panel with blank space and a margin of 5 % of the channel length; whole coordinates on its axes, without the '1e6' offset (potinar)
- `models.barrier.postprocess` processes every case again only when the `postprocess` section (block 4) or the points file change, not with any change of the project file: a new case or a change in another block leaves the cases already processed as they are; the section used is kept in `postprocess_dir/postprocess_settings.json` (the first `postprocess` after this change processes every case once more) (potinar)
- `models.barrier.new_project` also writes `cases.xlsx` with the two example cases (`reference` and `manning_x1.1`), so a new project runs with one `all` instead of two; the project template compares every case with `reference` (`postprocess: reference: {case: reference}`, before `null`), so the example draws `vs_reference.png`; the message of `new` says that `inputs/` is empty, for the user's files; a project whose cases table does not exist yet loads even if its reference case is not listed (potinar)
- BARRIER user guide (`docs/models/barrier.rst`) rewritten as twelve steps from scratch, each one with what you need, what you get and what to check: compile BARRIER, install and point to it, check with the idealised channel, prepare the data (outside the workflow, with a checklist per input), describe the channel, build and check the geometry, set the simulation, define, prepare, run and analyse the cases, and run again; the reference (BARRIER files, outputs, parameters, common problems, coupling, the workflow from Python) in annexes (potinar)
- Example `models - E01 - swan_workflow` organised in the four blocks of the workflow and runnable as it comes: it creates the idealised beach of `new` with a variants table (base and `WCAP KOMEN delta=1`) and runs the six cases (checked with SWAN 41.51, about a minute) (potinar)
- `models.swan`: project template (`swan_template.yaml`), package docstring and command-line help organised in the four blocks of the workflow (the model, the cases, the runs, the analysis), as in `models.barrier`; same keys and values, existing project files are still valid (potinar)
- BARRIER guide (`docs/models/barrier.rst`), summary in `docs/models.rst` and example `models - E02 - barrier_workflow` organised in the four blocks of the workflow (the model, the cases, the runs, the analysis), with a quick start from `new` (potinar)
- `netCDF4` declared as a dependency (used by `models.barrier` to check the NetCDF outputs; it only came in through `intake-esgf` and `pyTMD`) (potinar)
- `models.barrier`: the list of cases of the project file is `cases` (`variants` still accepted); the environment variable `BARRIER_EXE` takes precedence over the configured executable (potinar)
- model readers/writers/runners moved from `common`, `processes` and `graphics` to `models`; the old names are deprecated aliases (removal in 4.0) (potinar)
- `processes` split by topic: `waves`, `coastal`, `hydrology`, `properties` (`processes.compute` kept for compatibility) (potinar)
- Delft3D plots read `.grd` files with `models.common.read_delft_grd` (potinar)

### Fixed
- `models.barrier` with pandas 3 (what a new environment installs): `extract_points` (and so `postprocess`, `extract` and the figures with points) stopped with `ValueError: assignment destination is read-only`, because pandas 3 returns read-only arrays; and the CSV readers asked for `float_precision="round_trip"`, deprecated in pandas 3 (a warning for every file). They now pass it only before pandas 3 (`inputs.EXACT`), which already reads every number exactly by default (checked with 600 000 values: none differs; pandas 2 without it changes 276 000). Results do not change. Found installing the wheel in a new environment (pandas 3.1.2) for the BARRIER package of Andrés Payo; the tests of the models pass with pandas 2.3 and 3.1 (potinar)
- `models.barrier.new_base_case` (and so the step `base`): `config.yaml` writes `tributaries_file: ''` when there are no tributaries. The empty key of before (and the `null` that `prepare` writes for it in each case) is read by BARRIER before its commit `bb98e6a` (branch `fix/config-options`, not merged: the build of GitHub too) as a file called `null`: it printed `cannot open …/null` and went on without tributaries, so results do not change. Base cases written before keep their file until `base --again` (potinar)
- `models.barrier.section_table` (and so `build_geometry`): when the lowest elevation of a profile is repeated (a flat bed), the bed is its point closest to the axis; before, it was the first one from the left, which in a flat channel put the bed at its left edge (`bed_offset` −140 m in a channel 300 m wide) and, when a long profile reached another channel at the same depth, took the bed and the table from that other channel. The tables above the bed do not change when the lowest points are in the same stretch: checked with the 525 sections of the Guadalquivir (task 09), where 16 profiles repeat their lowest point, 6 move their bed position (the row of level 0, `xl` = `xr`, which BARRIER only writes as the bank position of its output) and no table above the bed changes. The test of crossing sections in a sharp bend relied on the old choice (the bed in the other branch of the bend) and now has a channel that covers the centre of the bend (potinar)
- `models.barrier.plot_geometry_zoom` (`geometry_zoom.png`): without the blank bands around its square panels (potinar)
- `models.swan.plot_grids` and `inspect_grids` (`grids_boundaries.png`, `grids.png` of `inspect`): the open-sea boundary, usually over the darkest blue of the depth and along the frame of the axes, looked blue rather than red. The lines along the grid sides are now opaque, on top of everything and edged in white, with a margin around the grids; the stretches of `grids.png` go from yellow (shallow) to red (deep) instead of `plasma_r`, whose deep end was dark violet; the label of the origin of each grid is no longer hidden; and both figures are saved without the blank band above (potinar)
- `download.ERA5DataDownloadConfig`: `retry_delay` (default 60 s) and `min_file_size_mb` (default 0.1) were used but never set, so an existing file or a retry stopped the download with `AttributeError` (potinar)
- `models.common.write_tables` (every Excel table of the BARRIER and SWAN workflows): a write that failed half way left half a file, which the next step took as up to date (seen with `observations.xlsx`); now the file is written aside and takes its name only when it is complete (potinar)
- `models.swan`: the warnings of SWAN were not counted (`read_print` looked for `** Warning`, and SWAN also writes `** WARNING :`; `Terminating error` was not counted as an error): `warnings` of `convergence.xlsx` was 0 with warnings in `PRINT`. Now every kind of message is counted, and `convergence.xlsx` has the column `messages` (the distinct ones; existing projects get it with `postprocess --again` or the next new results). `run` says after each case what to look at (grids not converged, SWAN errors and warnings: `– inner: not converged (96.2 % < 97 %), 1 SWAN warning`) and sums it up at the end (`Warning: SWAN messages in 35 of 39 cases … 35 × Warning: Differences in wave height at the boundary (inner)`); with `MAXERR=2` SWAN computes in spite of errors of level 2, which were not shown. Guide: step 10 and annex D (potinar)
- SWAN guide, step 1 (compile SWAN): on macOS, a conda environment for gfortran, `make` and `perl` (`mamba create -n swan-build -c conda-forge fortran-compiler make perl`) instead of Homebrew's gcc, whose upgrades break the executable; `make omp LIBS_OMP=`, because `make config` writes `-static-libgcc` on macOS and the linker then looks for a static OpenMP library that conda does not have. Checked from scratch on macOS (gfortran 15.3, OpenMP, 30 s): step 3 runs, every grid converges and the results are the same as with the Homebrew build (potinar)
- BARRIER guide, step 1 (compile BARRIER): the commands failed on macOS (`ReleaseFast` passes options of the Linux linker: `ld: unknown option: --gc-sections`; Homebrew's `libomp` is not found by Apple's compiler). Now one conda environment for the compiler and the libraries, the same on macOS and Linux/WSL (`mamba create -n barrier-build -c conda-forge cmake make pkg-config cxx-compiler libnetcdf yaml-cpp llvm-openmp`), `conda activate` and `RelWithDebInfo` on macOS; the system packages remain an option on Linux. Checked from scratch on macOS (new environment, clone from GitHub: compiled in 8 s with OpenMP, step 3 runs) (potinar)
- `models.barrier`: a boundary series in seconds counted from another day than `simulation.start` was shifted without a warning (e.g. the `tides.csv` of a case of 2021 starting on 1 May, used by a run starting on another day). Now `read_series` reads a BARRIER file next to the `config.yaml` of its case by date (its seconds count from that case's `run.start_date`), and the step `base` warns about any other series without dates (`Warning: simulation.discharge: discharge.csv has no dates: its seconds are taken from start…`); the guide (step 4, annex D) and the project template recommend dates. Results change only for runs that took a BARRIER file of another case and started on another day than that case (they were shifted) (potinar)
- Tables of changes (`cases.xlsx` of `models.barrier`, variants table of `models.swan`; `models.common.read_changes_table`): an Excel column with `TRUE`/`FALSE` and empty cells gave 1/0 instead of true/false (pandas read the column as numbers), and the names of the cases were read as YAML (`off` → `False`, `on` → `True`, `001` written as text → `1`); now each cell keeps its type and the names are text as written. Tables without these cells read the same (checked with the cases table of the Guadalquivir 2008 calibration) (potinar)
- BARRIER docs up to date with the code: in the guide, block 1 with its three sections, the case names of the project of `new` (`base_case`), the column names of the cases table in the calibration annex (`parameters.nmann_scale`, `simulation.salinity: null`), the message when the executable is not found, and the levels of the minimal example at km 10 and at the head (checked by running it and the project of `new` with BARRIER: same figures); in `docs/models.rst`, the summary with the column names and the three modes of the analysis, and the reference with the functions of `extract` and `observations` (it listed `postprocess_output`, which no longer exists); same in the example E02; `read_cases_table` docstring fixed for Sphinx (potinar)
- `models.barrier.section_profile` (and `set_section_parameter`, the cases' `along_channel.<column>.points`): `points` in any order; before, points not sorted by position (e.g. km listed from the upstream end) were interpolated wrongly without an error; results change only for unsorted points (potinar)
- `models.swan.run` writes `cases_overview.xlsx` again at the end, so its column `result` says which cases are finished (it stayed `pending` until the next `prepare`); `write_overview` reads the case names of `cases.csv` as text (numeric ids such as `1` or `001` broke it or lost their zeros) (potinar)
- `models.swan.plot_map` (and the map figures of `run` and `postprocess`, `plot_case_maps`) drew the fields on the XP/YP of the SWAN table, which keep only 4 significant digits (±50 m in x and ±500 m in y in UTM: the field came out in 1 km bands); they now use the node coordinates of the grid, as `plot_wave_field` already did. The km labels of the axes keep their decimals (13.5 was drawn as 14, repeated); also in `inspect_grids`. Colour bars with the name and units of the quantity (`QUANTITY_LABELS`, e.g. `Hs (m)`) and, in `plot_case_maps`, round levels. Checked with SWAN 41.51 on a project in UTM coordinates (potinar)
- `models.swan`: the command file ends with `COMPUTE` instead of `COMPUTE STATIONARY`; in stationary mode SWAN only reads that keyword with some compilers, and a gfortran build (macOS, Linux) computed and then stopped with "Illegal keyword: STATIONA", counted as an error of every case by `summary`. Same results (checked with SWAN 41.51 built with gfortran); `prepare` writes every case of existing projects again, so they become pending (potinar)
- `models.swan.run` stopped with an `OSError` when the executable could not be started (e.g. a Linux build on macOS, "Exec format error"), without logging the case; the case now fails with an error that explains it, like any other failed case (potinar)
- `models.barrier.compare` (and the comparison of `postprocess` with a reference) failed with a `KeyError` when the outputs had no salinity, e.g. a calibration of levels; it now compares the variables both outputs have, and `plot_comparison` leaves out the salinity row (potinar)
- `models.barrier.load_project`: the `cases` given in `overrides` were silently ignored (only the old name `variants` worked); they are now added to those of the project file (potinar)
- `models.barrier.run` stopped the whole batch with an `OSError` when the executable could not be started (e.g. a Linux/WSL build on macOS, "Exec format error"); `run_case` now raises a `RuntimeError` that explains it, and `run` marks the case as failed and goes on with the next one (potinar)
- `nesting` called non-existent `write.copla`/`copla` and `run_swan` without the executable (potinar)
- `read_copla` discarded the `grid` passed to it (potinar)
- `kobayashi_transport` works in a local cross-shore frame (normal to the isobaths, in the sense of the waves), as CSHORE; it takes the bed slope components `Sbx`, `Sby`; validated against CSHORE runs (example in 12_TESTs/cshore_perfil_simple) (potinar)
- `cshore.write_input` followed neither the number of title lines nor the conditional lines of CSHORE (`IWTRAN`, `IPOND`, `INFILT`, `SLPOT`, `RWH`) and glued values to labels; `cshore.read_output` read only the first output block and mislabelled `OYMOME`; it now returns every time step (`time` argument) with plain column names (potinar)
- Kobayashi transport compared with CSHORE: current normalized by the orbital velocity σT (was not), σT from the local Hrms (was the boundary Hs), breaker height (extra division by the wavelength), breaking dissipation coefficient ≥ 1, `Ps <= Pb`, bottom friction dissipation `(fb/2)·GF·σT³` (was `0.5·g·fb·U³`), breaking instead of breaking minus roller dissipation, bedload factor `(0.5 + Qb)`, bounded slope function, transport across the waves; results change (potinar)
- `hydraulic_radius` failed (undefined `df`); trapezoidal, triangular, circular and parabolic sections used the rectangular formulas. `water_elevation` uses the same geometries (potinar)
- `river_sediment_transport`: Yang failed (undefined `h`, wrong mask, second term dropped, natural instead of common logarithms, no result); Brownlie gave NaN (sign of the exponent of the critical Shields parameter, `np.std` of the diameters instead of `sigma_g`, no zero below the critical velocity) and accepts `"brownlie"`; Wilcock-Crowe ignored a given `Fs`, divided instead of multiplied to get the reference shear stress and skipped the last size class; `.loc` instead of chained assignment (silently ignored with pandas copy-on-write) (potinar)
- `settling_velocity` with `Wu_Wang` failed (undefined `d`, `d_ast`) (potinar)
- `coastline_evolution` called the non-existent `utils.nearest` (potinar)

## [3.2.7] - 2026-04-29
### Added
- fix range for upper tail threshold (potinar)

## [3.2.6] - 2026-04-27
### Added
- added environment.yml file (potinar)
- added func for download marine copernicus data (potinar)
- update nonstationary functions to fix bug with circular variables (potinar)

## [3.2.5] - 2025-12-09
### Added
- bug in temporal simulations transforming into degrees circular variables (mcobosb)
- bug creating the output directory for simulations (mcobosb)

## [3.2.0] - 2025-11-27
### Added
- added func for raster indicators (mcobosb)
- added example for presence_boundary (mcobosb)
- added example for influence_extent (mcobosb)
- added example for directional_influence (mcobosb)
- added draft for contributors.md (mcobosb)

## [3.1.2] - 2025-11-14
### Added
- version structure to versem (mcobosb)

## [v2026.3.1.1] - 2025-11-14
### Added
- clarifying version structure (mcobosb)
- rotation 90 heatmap (mcobosb)
- spatiotemporal funct (mcobosb)

## [v2026.3.0] - 2025-11-13
### Added
- added func for raster indicators (mcobosb)

## [v2026.2.5] - 2025-11-12
### Changed
- configuration of package installation (mcobosb)
- handling cartopy import known errors (mcobosb)
- update TODO list (mcobosb)
- added indicator plot (mcobosb)
- remove internal config load (mcobosb)

## [v2026.2.4] - 2025-11-11
### Changed
- update version 2026.2.4 (mcobosb)
- update docs in test-pypi (mcobosb)
- add packages to remove RTD error (mcobosb)
- suppress toc warning (mcobosb)
- update version 2026.2.0 (mcobosb)
- update TODO list (mcobosb)
- udpate examples (mcobosb)
- update functionality (mcobosb)
- update docs and requirements (mcobosb)
- update functions for downloading and drone missions (mcobosb)
- update remove author version at ini file (mcobosb)
- update functions, download and drone examples (mcobosb)
- update downloaded datasets (mcobosb)

## [v2026.2.0] - 2025-11-10
### Changed
- update TODO (mcobosb)
- update drone docs and nb (mcobosb)
- update data for drone examples (mcobosb)
- update alphabetic for dependencies (mcobosb)
- update dron examples (mcobosb)
- update dron functionality (mcobosb)

## [v2026.1.0] - 2025-11-05
### Changed
- update documentation (mcobosb)
- update links to doc in toml file (mcobosb)
- update publish-to-test (mcobosb)
- update raster (mcobosb)
- update todos (mcobosb)
- update to publish (mcobosb)
- update publish-to-test.pypi (mcobosb)
- update for documentation (mcobosb)
- update for documentation (mcobosb)
- update publish test-pypi and conf file ofr RTD (mcobosb)
- update for documentation in RTD (mcobosb)
- update for documentation in RTD (mcobosb)
- update docs file RTD (mcobosb)
- update toml and readme (mcobosb)
- update test-pypi.yml (mcobosb)
- update spatiotemporal functions (mcobosb)
- update docs spatiotemporal (mcobosb)
- update loguru (mcobosb)
- update gitignore (mcobosb)
- update logging to loguru (mcobosb)

## [v2026.0.0] - 2025-11-04
### Changed
- updated bug importing function (mcobosb)
- remove examples in docs and some functions (mcobosb)
- update check for circular variables (mcobosb)

## [v2025.2.0] - 2025-11-03
### Added
- update pyproject.toml (mcobosb)
- updated spatiotemporal functions (mcobosb)
- updated documentation of spatiotemporal (mcobosb)
- Create first battery of examples (mcobosb)
- upload first battery of tests (mcobosb)
- upload temporal package (mcobosb)
- upload spectral package (mcobosb)
- upload spatiotemporal package (mcobosb)
- upload spatial package (mcobosb)
- upload processes package (mcobosb)
- upload graphics package (mcobosb)
- upload download package (mcobosb)
- upload common package (mcobosb)
- include the first battery of test (mcobosb)

## [v2025.1.0] - 2025-10-31
### Changed
- update TODO (mcobosb)
- udpate dependencies (mcobosb)
- added readthedocs file (mcobosb)
- added sphinx documentation (mcobosb)
- update dependencies (mcobosb)
- ignore models folder (mcobosb)
- update modules and latex support for graphics (mcobosb)
- Add ignore to build_ doc files (mcobosb)
- update readme file (mcobosb)
- update readme file (mcobosb)
- update readme file (mcobosb)
- update readme file (mcobosb)
- update configuration and TODO files (mcobosb)
- update configuration and readme files (mcobosb)

## [v2025.0.0] - 2025-10-27
### Added
- Initial commit (Manuel Cobos)
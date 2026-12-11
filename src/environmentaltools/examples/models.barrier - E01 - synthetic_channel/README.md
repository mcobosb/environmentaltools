# BARRIER: synthetic channel (example models.barrier - E01)

The whole path of the BARRIER guide ("BARRIER: user guide" in the documentation of environmentaltools), steps 4
to 12, on a synthetic estuary: a straight channel 20 km long (upstream boundary at x = 0, mouth at x = 20 km),
300 m wide with its bed at −5 m, banks up to +2 m and slopes up to +6 m; an M2 tide of 1 m at the mouth, 50 m³/s
from upstream, sea water of 36 psu. One case, `base_case` (the base case as it is), 14 days.

What is here is what a user writes; everything else is made by the steps:

| File | Step | What it is |
|---|---|---|
| `make_inputs.py` | 4 | the data, outside the workflow: writes `inputs/` |
| `barrier.yaml` | 5–8 | the project file as it is after editing it (each section says its step) |

Steps 1 to 3 of the guide (compile BARRIER, install environmentaltools, check them with the idealised channel)
are done once per computer and are not repeated here. Write the path of your `barrier` in `executable` of
`barrier.yaml` (block 3), or set the environment variable `BARRIER_EXE`, which takes precedence.

Run the commands below from this folder, one after the other, and check what each one writes before going on.
What the steps write goes in `outputs/`, one folder per step (`1_base`, `2_prepare`, `3_run`, `4_postprocess`);
it and `inputs/` are ignored by git (`.gitignore`): delete them when you are done.

## Step 4. The data

```bash
python make_inputs.py
```

Writes `inputs/dem.tif` (a raster of 10 m cells, heights in the datum of the tide), `inputs/axis.csv` (x, y, from
the upstream boundary to the mouth) and `inputs/tide.csv` (dates and level, every 10 minutes, 1 to 16 January
2020). The discharge and the salinities are constants of `barrier.yaml`.
**Check:** each file meets the checklist of step 4 of the guide.

## Steps 5 to 7. The geometry, the parameters and the simulation

`barrier.yaml` already has the sections `geometry` (step 5), `parameters` and `simulation` (step 7). The step
`base` writes the base case from them:

```bash
python -m environmentaltools.models.barrier base barrier.yaml
```

Writes `outputs/1_base/base_case/` (`cross-sections.csv`, `along_channel_data.csv`, `config.yaml`, `tides.csv`,
`discharge.csv`) and `outputs/1_base/report/` (`geometry.png`, `geometry_zoom.png`, `geometry_report.xlsx`, `sections.csv`,
`parameters.png`, `forcings.png` and the signatures of each section).
**Check (step 6):** on the screen, 41 sections every 500 m with the same bed and width. In `geometry.png`, the
sections in plan from upstream (left) to the mouth (right), a flat bed and width, and the tables (black) on the DEM
(brown) in the four example sections. In `geometry_zoom.png`, the sections do not cross and the wet line at 1 m
stays in the channel. In `geometry_report.xlsx`, no `open_end` nor `crosses_next`, `bed_offset` and `bed_ridge` 0
and no `area_jump`.
**Check (step 7):** `parameters.png` (Manning n 0.025, Sf and β 1 along the channel), `forcings.png` (the tide,
the discharge and the salinities over the whole run, from 1 to 15 January) and `outputs/1_base/base_case/config.yaml`; no
warnings on the screen.

## Step 8. The cases

Nothing to run: the section `cases` of `barrier.yaml` has one case, `base_case: {}`, the base case as it is. With
more cases a table (`cases_file: cases.xlsx`) is easier.
**Check:** the names of the cases are unique.

## Step 9. Prepare the cases

```bash
python -m environmentaltools.models.barrier prepare barrier.yaml
```

Writes `outputs/2_prepare/base_case/` (the files of the base case, `variant.json`, `base_signature.txt`,
`section_parameters.png`), `outputs/2_prepare/cases.csv` and `outputs/2_prepare/cases_overview.xlsx`.
**Check:** `cases_overview.xlsx` has nothing in orange (the case does not change the base case) and `prepare`
prints no warning of the configuration.

## Step 10. Run the cases

```bash
python -m environmentaltools.models.barrier run barrier.yaml
```

Writes `outputs/3_run/base_case/` (the NetCDF output, `barrier_console.txt`, the log of BARRIER and `done.json`)
and `outputs/3_run/run_log.csv`.
**Check:** `OK` for the case. The log of BARRIER (`outputs/3_run/base_case/base_case.log`) may say `HIGH CFL` once at
the start, when the tide enters the channel at rest: BARRIER lowers its Courant number for a while and raises it
again (its own control of the time step).

## Step 11. Analyse the results

```bash
python -m environmentaltools.models.barrier postprocess barrier.yaml
```

Writes `outputs/4_postprocess/extract/base_case/`: `timeseries.xlsx` (sheets `eta`, `S`, `forcings`, `points`, `legend`),
`timeseries_eta.png`, `timeseries_S.png` and `along_channel_S.png`.
**Check:** the sheet `points` puts each point in the section of its km, on the axis; the sheet `forcings`
reproduces the series of step 7 (from the first output on: the first one is the water at rest). The tide enters
the whole channel and the salinity stays between 0 and the sea value, entering from the mouth.

## Step 12. Change something and run again

Change Manning n in `barrier.yaml` (`parameters: nmann: 0.03`) and run the four steps again:

```bash
python -m environmentaltools.models.barrier all barrier.yaml
```

**Check:** `Geometry` and `Simulation` are `up to date`, `Parameters` writes `along_channel_data.csv` again (`the
section changed`); `prepare` creates `base_case` again (`the base case changed`), `run` runs it and
`postprocess` extracts it again. Running `all` once more without changes does nothing: `up to date`, `kept`,
`pending: 0`.

# SWAN: synthetic beach (example models.swan - E01)

The whole path of the SWAN guide ("SWAN: user guide" in the documentation of environmentaltools), steps 4 to 12,
on a synthetic coast: a straight beach with parallel depth contours (40 m deep 8 km offshore), one oblique sea state
(Hs 2 m, Tp 10 s, from 200°, wind 10 m/s) and four output points along a cross-shore profile (20, 10, 5 and 2 m
deep). Two variants: `base` and `komen1` (the whitecapping of Delft3D-WAVE 4.07).

What is here is what a user writes; everything else is made by the steps:

| File | Step | What it is |
|---|---|---|
| `make_inputs.py` | 4 | the data, outside the workflow: writes `inputs/` |
| `swan.yaml` | 5–8 | the project file as it is after editing it (each section says its step) |
| `variants.csv` | 8 | the variants table |

Steps 1 to 3 of the guide (compile SWAN, install environmentaltools, check them with the idealised beach) are
done once per computer and are not repeated here. Write the path of your `swan.exe` in `executable` of
`swan.yaml` (block 3), or set the environment variable `SWAN_EXE`, which takes precedence.

Run the commands below from this folder, one after the other, and check what each one writes before going on.
Every output is ignored by git (`.gitignore`): delete them when you are done.

## Step 4. The data

```bash
python make_inputs.py
```

Writes `inputs/bathymetry.xyz` (x, y, depth positive downwards), `inputs/states.csv` (one row: `oblique`) and
`inputs/points.csv` (`P20`, `P10`, `P05`, `P02`).
**Check:** each file meets the checklist of step 4 of the guide.

## Steps 5 and 6. The grids and the boundaries

`swan.yaml` already has the grids (step 5) and the boundary of the outer grid (step 6). Draw them:

```bash
python -m environmentaltools.models.swan inspect swan.yaml
```

Writes `grids.png`, `grids_stretches.xlsx` and `grids_boundaries.png`.
**Check:** in `grids_stretches.xlsx` the longest, deepest stretch is `outer`, side `j = 0`, `segment_ij`
`[0, 0, 120, 0]` (30 km at 40 m): the boundary written in `swan.yaml`. In `grids_boundaries.png` that side is red,
the nested grid and the four points are inside the outer grid, and no warning of nodes outside the bathymetry
points is printed.

## Steps 7 and 8. Physics, outputs and cases

Nothing to run: they are sections of `swan.yaml` (physics as the template; points and maps of `inner`) and the
tables `inputs/states.csv` and `variants.csv`.
**Check:** the ids are unique and the columns of `states: columns` exist in `inputs/states.csv`.

## Step 9. Prepare the cases

```bash
python -m environmentaltools.models.swan prepare swan.yaml
```

Writes `cases/` (`_common/`, `base/oblique/`, `komen1/oblique/`, `cases.csv`), `cases/cases_overview.xlsx` and
`cases/states.png`.
**Check:** `states.png` shows one state at Tp 10 s, Hs 2 m, coming from 200° with wind from 200°.
`cases_overview.xlsx`: two cases `created`, `pending`; in the sheet `variants` only `physics.wcap` changes;
the sheet `grids` has `outer` then `inner`. In `cases/base/oblique/INPUT_1_outer`: `BOUN SEGMENT IJ 0 0 120 0`
with `PAR 2.00 10.00 200.00`, `WIND 10.00 200.00` and the physics of the template.

## Step 10. Run the cases

```bash
python -m environmentaltools.models.swan run swan.yaml
```

Writes `results/<variant>/oblique/` (tables and map of each grid, `PRINT_<grid>`, `done.json`) and
`results/run_log.csv`.
**Check:** `OK` for both cases. The nested grid gives the warning `Differences in wave height at the boundary`:
in `PRINT_inner` the nodes listed are in the row of the coast (`iy = 101`), with waves of a few decimetres, so it is
harmless (annex D of the guide). The column `result` of `cases_overview.xlsx` is now `done`.

## Step 11. Analyse the results

```bash
python -m environmentaltools.models.swan postprocess swan.yaml
```

Writes in `postprocess/`: `convergence.xlsx`, `extract/points.xlsx`, `extract/maps/<variant>/oblique.png`,
`compare/komen1_vs_base.xlsx` and `.png`, and `compare/maps/komen1_vs_base_oblique.png`.
**Check:** in `convergence.xlsx` every grid `converged` with `errors` 0. In `points.xlsx` and the maps, the waves
turn towards the coast (the direction gets closer to 180°, the normal to the coast, from P20 to P02) and break in
shallow water (Hs drops at P02). In `compare/`, the summary first: what `komen1` changes at each point.

## Step 12. Change something and run again

Add a row to `variants.csv` (a column for a new key, empty in the other rows):

```
variant,description,physics.wcap,boundary_spectrum.spreading_value
base,validated set-up,,
komen1,as Delft3D-WAVE 4.07,WCAP KOMEN delta=1,
spread2,wider directional spreading,,2
```

```bash
python -m environmentaltools.models.swan all swan.yaml
```

**Check:** `prepare` says `1 created, 0 updated, 2 kept`; `run` runs only `spread2/oblique`; `postprocess` writes
the maps of `spread2` and `compare/spread2_vs_base.*`, and leaves the maps of the other cases `up to date`.

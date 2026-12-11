"""Step 4 of the BARRIER guide (outside the workflow): the input files of the synthetic channel → inputs/.

A straight estuary 20 km long along x, the upstream boundary at x = 0 and the mouth at x = 20 km, with the same
cross-section everywhere: a channel 300 m wide with its bed at −5 m, banks rising to +2 m 400 m from the axis and
slopes up to +6 m 900 m from it (above the highest level of the tables). The level at the mouth is an M2 tide of
1 m with dates. In a real project this script reads, combines and converts the data of the site; the workflow takes
the files as they are, so they must meet the checklist of step 4.

    python make_inputs.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

inputs = Path(__file__).parent / "inputs"
inputs.mkdir(exist_ok=True)

# the DEM: one raster, in metres, heights in the datum of the tide, the bed under the water, covering the channel
# and both banks along the whole axis (here 1.2 km on each side, beyond half_width of barrier.yaml)
cell = 10.0
x = np.arange(-500, 20500 + cell / 2, cell)                    # cell centres, west → east
y = np.arange(1200, -1200 - cell / 2, -cell)                   # north → south, as a raster is stored; one row of
                                                               # cells centred on the axis (y = 0): a symmetric channel
d = np.abs(y)[:, None] * np.ones_like(x)[None, :]              # distance to the axis (m)
z = np.interp(d, [0, 150, 400, 900, 1200], [-5, -5, 2, 6, 6])   # cross-section: bed, banks, slopes
with rasterio.open(inputs / "dem.tif", "w", driver="GTiff", height=z.shape[0], width=z.shape[1], count=1,
                   dtype="float32", transform=from_origin(x[0] - cell / 2, y[0] + cell / 2, cell, cell),
                   nodata=-9999) as dst:
    dst.write(z.astype("float32"), 1)

# the channel axis: points x, y in the coordinates of the DEM, from the upstream boundary to the mouth, inside the
# channel
pd.DataFrame({"x": [0.0, 20000.0], "y": [0.0, 0.0]}).to_csv(inputs / "axis.csv", index=False)

# the level at the mouth: dates and level (m, datum of the DEM), every 10 minutes, covering the whole run
time = pd.date_range("2020-01-01", "2020-01-16", freq="10min")
hours = (time - time[0]) / pd.Timedelta(hours=1)
pd.DataFrame({"time": time, "level": np.round(1.0 * np.cos(2 * np.pi * hours / 12.42), 4)}).to_csv(
    inputs / "tide.csv", index=False)

print(f"{inputs}: dem.tif ({z.shape[1]} × {z.shape[0]} cells of {cell:g} m, {z.min():g} to {z.max():g} m), "
      f"axis.csv (20 km, upstream → mouth), tide.csv ({len(time)} values, {time[0]:%Y-%m-%d} to {time[-1]:%Y-%m-%d})")

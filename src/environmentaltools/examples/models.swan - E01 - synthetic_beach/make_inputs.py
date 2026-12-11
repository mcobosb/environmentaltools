"""Step 4 of the SWAN guide (outside the workflow): the input files of the synthetic beach → inputs/.

A straight beach with parallel depth contours: the coast runs along x at y = 8 km and the depth grows linearly
to 40 m at y = 0. One sea state, oblique to the coast, and four output points along a cross-shore profile.
In a real project this script reads, combines and converts the data of the site; the workflow takes the files
as they are, so they must meet the checklist of step 4.

    python make_inputs.py
"""
from pathlib import Path

import pandas as pd

from environmentaltools.models import swan

inputs = Path(__file__).parent / "inputs"
inputs.mkdir(exist_ok=True)

# the bathymetry: xyz points (x, y, depth positive downwards, no header), in metres, covering every grid and
# reaching beyond the coast (land, negative depths)
xyz = swan.planar_beach(length=30000, width=8000, offshore_depth=40, spacing=100,
                        file_name=inputs / "bathymetry.xyz")

# the sea states: one row per state, at the open-sea boundary; directions nautical (coming from)
pd.DataFrame({"id": ["oblique"], "Hs": [2.0], "Tp": [10.0], "DirM": [200.0],
              "Vv": [10.0], "DirV": [200.0]}).to_csv(inputs / "states.csv", index=False)

# the output points: name, x, y in the coordinates of the grids; a cross-shore profile at 20, 10, 5 and 2 m deep
pd.DataFrame({"name": ["P20", "P10", "P05", "P02"], "x": [15000.0] * 4,
              "y": [4000.0, 6000.0, 7000.0, 7600.0]}).to_csv(inputs / "points.csv", index=False)

print(f"{inputs}: bathymetry.xyz ({len(xyz)} points, depth {xyz.depth.min():.1f} to {xyz.depth.max():.1f} m), "
      "states.csv (1 state), points.csv (4 points)")

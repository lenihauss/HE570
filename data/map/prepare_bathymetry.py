"""Clip the 50 m bathymetry grid (B1008_grid50_utm33.xyz, UTM zone 33, depth positive)
to the Fig. 1 area and save it as a small file that is kept in the repo.
The original .xyz (159 MB) is not in git; see README for the source."""
import os
import numpy as np
import pandas as pd
os.chdir(os.path.dirname(os.path.abspath(__file__)))

d = pd.read_csv("B1008_grid50_utm33.xyz", sep=" ", header=None, names=["x", "y", "depth"])
d = d.query("-56000 <= x <= -5000 and 6753000 <= y <= 6798000")   # Fig. 1 area + margin
grid = d.pivot(index="y", columns="x", values="depth")            # regular 50 m grid, NaN on land
np.savez_compressed("bathymetry_B1008_clip.npz", x=grid.columns.values, y=grid.index.values,
                    depth=grid.values.astype("float32"))
print(grid.shape)

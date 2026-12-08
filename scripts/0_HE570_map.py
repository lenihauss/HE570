"""Fig. 1: study area (Masfjorden, Lurefjorden) with overview inset.

Coastlines: GSHHG v2 (Wessel & Smith 1996), clipped and stored in data/map/*.json.
Bathymetry: 50 m grid B1008_grid50_utm33.xyz, clipped to data/map/bathymetry_B1008_clip.npz.
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MultipleLocator
from matplotlib.patches import Polygon, Rectangle
from scipy.ndimage import gaussian_filter
from pyproj import Transformer
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # run from parent folder of scripts/

LAND, WATER = "#d9d9d9", "#eaf2f8"
EXTENT = (4.85, 5.62, 60.6, 60.92)  # lon_min, lon_max, lat_min, lat_max


def degmin(hemi):
    """Tick formatter for decimal degrees -> 5°10'E"""
    def fmt(x, pos):
        d, m = divmod(round(abs(x) * 60), 60)
        return f"{d}°{m:02d}'{hemi}"
    return FuncFormatter(fmt)


def draw_land(ax, file, lw):
    for p in json.load(open(file))["polygons"]:
        ax.add_patch(Polygon(p, fc=LAND, ec="0.3", lw=lw, zorder=2))


# station positions = BOP profile positions from the UVP5 metadata
meta = pd.read_csv("data/UVP5_detailed/Export_metadata_summary.tsv", sep="\t", encoding="latin-1")
central = {"M7": (5.416, 60.872), "L7": (5.151, 60.694)}

fig, ax = plt.subplots(figsize=(7.5, 5))
ax.set_facecolor(WATER)

# bathymetry (50 m grid, UTM33 -> lon/lat), clipped by map/prepare_bathymetry.py
b = np.load("data/map/bathymetry_B1008_clip.npz")
x, y = np.meshgrid(b["x"], b["y"])
lon, lat = Transformer.from_crs(25833, 4326, always_xy=True).transform(x, y)
# light Gaussian smoothing (sigma = 2 cells = 100 m); NaN (land) is excluded via normalised convolution
z = b["depth"]
w = gaussian_filter(np.isfinite(z).astype(float), 2)
z = np.where(np.isfinite(z), gaussian_filter(np.nan_to_num(z), 2) / w, np.nan)
cf = ax.contourf(lon, lat, z, levels=np.arange(0, 551, 25), cmap="Blues", extend="max", zorder=1)
cs = ax.contour(lon, lat, z, levels=[100, 200, 300, 400], colors="k", linewidths=0.3, alpha=0.6, zorder=1.5)
cb = fig.colorbar(cf, ax=ax, shrink=0.8, pad=0.02, label="Depth (m)", ticks=range(0, 551, 100))
cb.add_lines(cs)  # mark isolines on the colour bar instead of labelling them in the map

draw_land(ax, "data/map/coast_fjords.json", 0.4)
ax.scatter(meta.Longitude, meta.Latitude, s=12, c="k", zorder=3, label="BOP profiles")
for name, (lon, lat) in central.items():
    ax.scatter(lon, lat, s=70, c="red", ec="k", zorder=4)
    ax.annotate(name, (lon, lat), xytext=(6, 6), textcoords="offset points", weight="bold", color="red", zorder=5)
ax.text(5.48, 60.895, "Masfjorden", style="italic", zorder=5)
ax.text(4.95, 60.69, "Lurefjorden", style="italic", zorder=5)
ax.text(5.17, 60.77, "Fensfjorden", style="italic", rotation=-28, zorder=5)

ax.set_xlim(EXTENT[:2])
ax.set_ylim(EXTENT[2:])
ax.set_aspect(1 / np.cos(np.deg2rad(60.76)))  # equal distances in x and y
ax.xaxis.set_major_locator(MultipleLocator(10 / 60))  # every 10'
ax.yaxis.set_major_locator(MultipleLocator(5 / 60))   # every 5'
ax.xaxis.set_major_formatter(degmin("E"))
ax.yaxis.set_major_formatter(degmin("N"))
ax.legend(loc="lower right", fontsize=8)

# overview inset (southern Norway) with study area marked
ins = ax.inset_axes([0.0, 0.58, 0.3, 0.42])
ins.set_facecolor(WATER)
draw_land(ins, "data/map/coast_overview.json", 0.2)
ins.add_patch(Rectangle((EXTENT[0], EXTENT[2]), EXTENT[1] - EXTENT[0], EXTENT[3] - EXTENT[2],
                        fc="none", ec="red", lw=1.5, zorder=3))
ins.plot(5.32, 60.39, "ko", ms=2, zorder=3)  # Bergen
ins.text(5.6, 60.1, "Bergen", fontsize=6, zorder=3)
ins.text(3.0, 58.6, "North\nSea", fontsize=6, style="italic")
ins.text(8.5, 61.5, "Norway", fontsize=7)
ins.set_xlim(2, 12)
ins.set_ylim(57.5, 63.5)
ins.set_aspect(1 / np.cos(np.deg2rad(60.5)))
ins.set_xticks([])
ins.set_yticks([])

fig.savefig("plots/Fig1_map.png", dpi=300, bbox_inches="tight")
fig.savefig("plots/Fig1_map.pdf", bbox_inches="tight")
plt.show()

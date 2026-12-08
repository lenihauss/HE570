"""Fig. 3: mean (±SD) CTD profiles at the central stations of Masfjorden (A) and Lurefjorden (B).

Data: HE570 CTD, PANGAEA https://doi.pangaea.de/10.1594/PANGAEA.931411
Download it as tab-delimited text ("Download dataset as tab-delimited text")
and save it as data/CTD/HE570-ctd.tab.
"""
import os
import pandas as pd
import matplotlib.pyplot as plt
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # run from parent folder of scripts/

# PANGAEA .tab: metadata header between /* and */, then the table
with open("data/CTD/HE570-ctd.tab", encoding="utf-8") as f:
    header_end = next(i for i, line in enumerate(f) if line.startswith("*/"))
ctd = pd.read_csv("data/CTD/HE570-ctd.tab", sep="\t", skiprows=header_end + 1)
ctd = ctd.rename(columns={"Depth water [m]": "depth", "Temp [°C]": "temp", "Sal": "salinity",
                          "O2 [µmol/l]": "ox", "Fluorometer [arbitrary units]": "chl"})

STATIONS = {  # panel label: (name, lat/lon box of the central station, as in the other scripts)
    "A": ("Masfjorden", "60.87 <= Latitude <= 60.875 & 5.41 <= Longitude <= 5.42"),
    "B": ("Lurefjorden", "60.69 <= Latitude <= 60.698 & 5.14 <= Longitude <= 5.16"),
}
# moored instruments: depths (m) per station
MOORINGS = {
    "Masfjorden": {"Sediment trap": [100, 200, 400], "UVP6-LF": [30, 80, 180, 350],
                   "LISST-Holo/200": [82], "WBAT": [180]},
    "Lurefjorden": {"Sediment trap": [100, 200, 370], "UVP6-LF": [30, 80, 180, 350],
                    "LISST-Holo/200": [82], "WBAT": [180]},
}
MARKERS = {"Sediment trap": "v", "UVP6-LF": "o", "LISST-Holo/200": "D", "WBAT": "s"}
# variable: (colour, axis range, axis label, axis position: 0 = inner, 40 = outward by 40 pt)
VARS = {
    "temp": ("red", (0, 11), "Temperature (°C)", "bottom", 0),
    "chl": ("green", (0, 3), "Chlorophyll-$a$ fluorescence (a.u.)", "bottom", 40),
    "ox": ("blue", (0, 350), "Oxygen (µmol L$^{-1}$)", "top", 0),
    "salinity": ("black", (30, 36), "Salinity", "top", 40),
}


def mean_profile(query):
    """mean and SD per depth for all casts at one station"""
    return ctd.query(query).groupby("depth")[list(VARS)].agg(["mean", "std"])


def plot_mooring(ax, mooring):
    """instrument depths as markers on a mooring line, in a narrow strip next to the profiles"""
    ax.plot([0.5, 0.5], [0, max(max(d) for d in mooring.values()) + 20], c="0.5", lw=0.8)
    for i, (inst, depths) in enumerate(mooring.items()):
        x = 0.2 + 0.2 * i   # one column per instrument type, so equal depths do not overlap
        ax.scatter([x] * len(depths), depths, marker=MARKERS[inst], s=30, fc="white", ec="k",
                   lw=0.8, zorder=5, label=inst)
    ax.set_xlim(0, 1)
    ax.axis("off")


def plot_station(ax, prof):
    for i, (var, (c, xlim, label, side, offset)) in enumerate(VARS.items()):
        a = ax if i == 0 else ax.twiny()   # one x axis per variable, shared depth axis
        m, sd = prof[var]["mean"], prof[var]["std"]
        a.fill_betweenx(prof.index, m - sd, m + sd, color=c, alpha=0.3, lw=0)
        a.plot(m, prof.index, c=c)
        a.set_xlim(xlim)
        a.xaxis.set_ticks_position(side)
        a.xaxis.set_label_position(side)
        a.spines[side].set_position(("outward", offset))
        a.set_xlabel(label, color=c)
        a.tick_params(axis="x", colors=c)
    ax.set_ylim(480, 0)
    ax.set_ylabel("Depth (m)")


# per station: profile panel + narrow mooring strip, all on one depth axis
fig, axes = plt.subplots(1, 4, figsize=(10.5, 6.8), sharey=True, gridspec_kw={"width_ratios": [1, 0.15, 1, 0.15]})
for (ax, strip), (panel, (name, query)) in zip([axes[:2], axes[2:]], STATIONS.items()):
    plot_station(ax, mean_profile(query))
    plot_mooring(strip, MOORINGS[name])
    ax.text(0.2, 0.03, panel, transform=ax.transAxes, weight="bold", fontsize=14)
    ax.text(0.28, 0.03, name, transform=ax.transAxes, style="italic", fontsize=11)
axes[2].set_ylabel("")
h, l = axes[3].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=4, fontsize=9, frameon=False,
           title="Moored instruments", title_fontsize=9)
fig.subplots_adjust(wspace=0.05)

fig.savefig("plots/Fig3_CTD_profiles.png", dpi=300, bbox_inches="tight")
fig.savefig("plots/Fig3_CTD_profiles.pdf", bbox_inches="tight")
plt.show()

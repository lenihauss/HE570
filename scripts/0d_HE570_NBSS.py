"""Particle size spectra of all instruments: NBSS, spectral slopes and POC (Figs. 4-6).

NBSS as in PSSdb (Dugenne et al., 2024, ESSD 16, 2971-2999):
  ESD -> spherical biovolume; NBSS = biovolume in a size class / biovolume width of the class
  (um3 L-1 um-3). Slope = linear fit of log10 NBSS vs log10 biovolume, from the class with the
  highest NBSS to the last class before three consecutive empty classes. For the UVPs, classes
  with <= 4 particles count as empty (counts from the sampled volume, ca. 400 L per 5 m bin);
  for the other instruments (< 1 L per 5 m bin) this count filter is not applied.
  Fits with < 5 classes or R2 <= 0.8 are dropped.
Classes below each instrument's lower size limit (MIN_ESD, as in Fig. 2) are not used.
POC per particle (Kriest, 2002, as in Kiko et al., 2017; ESD in cm), summed over the fitted size range
from POC_MIN (100 um) upwards:
  content 273 * 106/16 * ESD^1.62 nmol C = 21.72 * ESD^1.62 ug C
  flux    2.8649 * ESD^2.24 mg C m-2 d-1 (content x sinking speed 132 * ESD^0.62 m d-1)
"""
import os
import re
from glob import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # run from parent folder of scripts/

DZ = 5  # depth bin (m)
STATIONS = {"Masfjorden": "60.87 <= Latitude <= 60.875 & 5.41 <= Longitude <= 5.42",
            "Lurefjorden": "60.69 <= Latitude <= 60.698 & 5.14 <= Longitude <= 5.16"}
MIN_ESD = {"UVP5-HD": 100, "UVP6-HF": 100, "PIScO": 100, "ROSINA": 35, "ISC": 55, "LISST-200X": 1}  # um, as in Fig. 2
POC_MIN = 100  # um: Kriest (2002) relationships are for aggregates; same lower limit for all instruments
COLORS = {"UVP5-HD": "black", "UVP6-HF": "tab:blue", "PIScO": "tab:orange", "ROSINA": "tab:green",
          "ISC": "tab:cyan", "LISST-200X": "tab:red"}


def zbin(z):
    """depth -> mid of its 5 m bin"""
    return (np.floor(np.asarray(z) / DZ) + 0.5) * DZ


def to_long(conc, lo, hi, inst, station, cast, n=None):
    """conc: depth x class table (# L-1), columns 0..k; lo/hi: ESD class limits (um)"""
    t = conc.rename_axis("depth").reset_index().melt("depth", var_name="k", value_name="conc")
    t["n"] = np.nan if n is None else n.rename_axis("depth").reset_index().melt("depth", var_name="k")["value"].values
    t["lo"], t["hi"] = np.asarray(lo)[t.k.astype(int)], np.asarray(hi)[t.k.astype(int)]
    return t.assign(instrument=inst, station=station, cast=cast)


# ---------- loaders: one long table per instrument ----------
def load_uvp(folder, inst):
    """EcoPart export, already in 5 m bins; counts = concentration x sampled volume"""
    meta = pd.read_csv(f"{folder}/Export_metadata_summary.tsv", sep="\t", encoding="latin-1")
    par = pd.read_csv(f"{folder}/PAR_Aggregated.tsv", sep="\t", encoding="latin-1")
    cols = [c for c in par.columns if re.match(r"LPM \([\d.]+-", c)]          # closed classes only
    lim = [re.search(r"([\d.]+)-([\d.]+) (µm|mm)", c).groups() for c in cols]
    lo = np.array([float(a) * (1000 if u == "mm" else 1) for a, b, u in lim])
    hi = np.array([float(b) * (1000 if u == "mm" else 1) for a, b, u in lim])
    out = []
    for st, q in STATIONS.items():
        for prof in meta.query(q).profile:
            p = par[par.profile == prof].set_index("Depth [m]")
            conc = p[cols].set_axis(range(len(cols)), axis=1)
            out.append(to_long(conc, lo, hi, inst, st, prof, conc.mul(p["Sampled volume [L]"], axis=0)))
    return pd.concat(out)


def load_pisco():
    """5 m bins; column headers read as ESD class midpoints in um (to be confirmed by V. Dausmann)"""
    out = []
    for st, f in [("Masfjorden", "data/PISCO/HE570_bop_014.csv"), ("Lurefjorden", "data/PISCO/HE570_bop_032.csv")]:
        d = pd.read_csv(f, index_col=0)
        mid = d.columns.astype(float).values
        d.index, d.columns = d.index + DZ / 2, range(len(mid))
        out.append(to_long(d, mid / 10**0.05, mid * 10**0.05, "PIScO", st, os.path.basename(f)))
    return pd.concat(out)


def load_rosina():
    """one row per image (# L-1, 82.2 mL per image); classes 48.75 um x 1.26^k, last open class dropped"""
    lim = 48.75 * 1.26 ** np.arange(21)
    out = []
    for st, d in [("Masfjorden", "data/ROSINA/ROSINA_P14-M7-61"), ("Lurefjorden", "data/ROSINA/ROSINA_P30-L7-157")]:
        x = pd.read_csv(glob(f"{d}/*_BinnedData_*.txt")[0], sep=r"\s+", skiprows=26, header=None).iloc[:, 1:21]
        z = zbin(pd.read_csv(f"{d}/BinnedCTD/Depth.txt", header=None)[0])
        x.columns = range(20)
        out.append(to_long(x.groupby(z).mean(), lim[:-1], lim[1:], "ROSINA", st, d.split("/")[1],
                           (x / 12.1629).groupby(z).sum()))
    return pd.concat(out)


def load_isc():
    """1 m rows (# L-1). Class limits = BinnedData/ESD.txt / pi: ESD.txt was computed as
    2*sqrt(A*pi)*px instead of 2*sqrt(A/pi)*px. First class (0-5 px) and last open class dropped.
    Folder ISC-P30-M7-61 is station L7 (HE570-L7-157, 13 March 2021) according to its metadata."""
    out = []
    for st, d in [("Masfjorden", "data/ROSINA/ISC-P14-M7-61"), ("Lurefjorden", "data/ROSINA/ISC-P30-M7-61")]:
        lim = np.loadtxt(f"{d}/BinnedData/ESD.txt").ravel() / np.pi * 1000          # um
        x = pd.read_csv(f"{d}/BinnedData/ParticlesBinned.txt", sep=r"\s+", header=None).iloc[:, 1:20]
        z = zbin(np.loadtxt(f"{d}/BinnedData/Depth.txt"))
        x.columns = range(19)
        out.append(to_long(x.groupby(z).mean(), lim[1:20], lim[2:21], "ISC", st, d.split("/")[1]))
    return pd.concat(out)


def load_lisst():
    """volume concentration (uL L-1) per class -> # L-1; one profile on 9 March 2021 (Masfjorden)"""
    d = pd.read_csv("data/LISST/lisst200.txt", sep="\t", encoding="latin-1")
    mid = d.columns[2:].astype(float).values
    e = np.sqrt(mid[1:] * mid[:-1])                                   # geometric class limits
    lo, hi = np.r_[mid[0] ** 2 / e[0], e], np.r_[e, mid[-1] ** 2 / e[-1]]
    vol = d.iloc[:, 2:].groupby(zbin(d.depth)).mean()
    conc = vol * 1e9 / (np.pi / 6 * mid**3)                           # 1 uL = 1e9 um3
    conc.columns = range(len(mid))
    return to_long(conc, lo, hi, "LISST-200X", "Masfjorden", "lisst200")


# ---------- NBSS, slope and POC per instrument, cast and depth bin ----------
def biovol(d):
    return np.pi / 6 * d**3                                           # um3


def fit(g):
    g = g.sort_values("esd")
    y = g.nbss.values
    if np.isnan(y).all():
        return pd.Series(dtype=float)
    i0 = i1 = int(np.nanargmax(y))
    empty = 0
    for i in range(i0 + 1, len(y)):                                   # stop before 3 empty classes
        empty = empty + 1 if np.isnan(y[i]) else 0
        if empty == 3:
            break
        if empty == 0:
            i1 = i
    r = g.iloc[i0:i1 + 1]
    s = r.dropna(subset=["nbss"])
    out = {"esd_min": r.lo.iloc[0], "esd_max": r.hi.iloc[-1], "n_classes": len(s)}
    if len(s) >= 5:
        x, yy = np.log10(s.bv), np.log10(s.nbss)
        b, a = np.polyfit(x, yy, 1)
        r2 = np.corrcoef(x, yy)[0, 1] ** 2
        if r2 > 0.8:
            out.update(slope=b, intercept=a, r2=r2)
    r = r[r.esd >= POC_MIN]
    n_m3, d_cm = r.conc.fillna(0) * 1e3, r.esd / 1e4
    out["poc"] = (n_m3 * 21.72 * d_cm**1.62).sum() / 1e3             # mg C m-3
    out["flux"] = (n_m3 * 2.8649 * d_cm**2.24).sum()                  # mg C m-2 d-1
    return pd.Series(out)


df = pd.concat([load_uvp("data/UVP5_detailed", "UVP5-HD"), load_uvp("data/UVP6hf_detailed", "UVP6-HF"),
                load_pisco(), load_rosina(), load_isc(), load_lisst()], ignore_index=True)
df["esd"] = np.sqrt(df.lo * df.hi)                                    # geometric class midpoint (um)
df["bv"] = biovol(df.esd)
df["nbss"] = df.conc * df.bv / (biovol(df.hi) - biovol(df.lo))       # um3 L-1 um-3
few = (df.n <= 4) & df.instrument.str.startswith("UVP")              # count filter for UVPs only
df["nbss"] = df.nbss.where((df.nbss > 0) & ~few)
df = df[df.lo >= df.instrument.map(MIN_ESD)]                          # below detection limit
res = df.groupby(["instrument", "station", "cast", "depth"]).apply(fit).unstack().reset_index()
res[["poc", "flux"]] = res[["poc", "flux"]].where(res[["poc", "flux"]] > 0)  # no particles >= POC_MIN
res.to_csv("results/NBSS_slopes_POC.csv", index=False)
print(res.groupby(["instrument", "station"])[["slope", "r2", "poc", "flux"]].median().round(3))

# ---------- Fig. 4: example spectra at 80-85 m ----------
fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), sharey=True)
for ax, st in zip(axes, STATIONS):
    for inst, c in COLORS.items():
        s = df[(df.station == st) & (df.instrument == inst) & (df.depth == 82.5)]
        if s.empty:
            continue
        m = s.groupby("bv").nbss.mean()                               # mean over casts (UVPs)
        ax.plot(m.index, m.values, "o-", c=c, ms=3, lw=1, label=inst)
    ax.set(xscale="log", yscale="log", xlabel="Biovolume (µm$^3$)", title=f"{st}, 80–85 m")
axes[0].set_ylabel("NBSS (µm$^3$ L$^{-1}$ µm$^{-3}$)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=6, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig("plots/Fig4_NBSS_80m.png", dpi=300)
fig.savefig("plots/Fig4_NBSS_80m.pdf")


# ---------- Figs. 5 and 6: depth profiles (mean +- SD over casts) ----------
def profiles(var, axes, xlabel, log=False):
    for ax, st in zip(axes, STATIONS):
        for inst, c in COLORS.items():
            p = res[(res.station == st) & (res.instrument == inst)].groupby("depth")[var].agg(["mean", "std"]).dropna(subset=["mean"])
            if p.empty:
                continue
            ax.fill_betweenx(p.index, p["mean"] - p["std"].fillna(0), p["mean"] + p["std"].fillna(0), color=c, alpha=0.2, lw=0)
            ax.plot(p["mean"], p.index, c=c, lw=1, label=inst)
        ax.set(xlabel=xlabel, title=st, xscale="log" if log else "linear")
    axes[0].set(ylim=(480, 0), ylabel="Depth (m)")


fig, axes = plt.subplots(1, 2, figsize=(8, 6), sharey=True, sharex=True)
profiles("slope", axes, "NBSS slope")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=6, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("plots/Fig5_NBSS_slopes.png", dpi=300)
fig.savefig("plots/Fig5_NBSS_slopes.pdf")

fig, axes = plt.subplots(1, 4, figsize=(13, 6), sharey=True)
profiles("poc", axes[:2], "POC (mg C m$^{-3}$)", log=True)
profiles("flux", axes[2:], "POC flux (mg C m$^{-2}$ d$^{-1}$)", log=True)
axes[2].set_ylabel("")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=6, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("plots/Fig6_POC.png", dpi=300)
fig.savefig("plots/Fig6_POC.pdf")
plt.show()

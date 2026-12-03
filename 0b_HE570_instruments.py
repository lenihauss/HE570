"""Fig. 2: optical instruments used on HE570 - simple drawings and size ranges (ESD).

Size ranges in mm. hi = None: upper limit open (set by field of view).
part/img = None: not yet known (drawn as '?'). Edit INSTRUMENTS to update.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Polygon, Ellipse
os.chdir(os.path.dirname(os.path.abspath(__file__)))  # run from repo folder

INSTRUMENTS = [  # name, reference, particles (lo, hi), images (lo, hi), drawing
    ("UVP5-HD", "Picheral et al.\n(2010)", (0.1, 2.66), (0.6, None), "uvp5"),
    ("UVP6-HF/LF", "Picheral et al.\n(2022)", (0.1, 2.0), (0.62, None), "uvp6"),
    ("PIScO", "this study", (0.1, None), None, "pisco"),
    ("CPICS", "Coastal Ocean\nVision", None, None, "cpics"),
    ("ROSINA", "Konrad\n(MARUM)", (0.035, 3.9), None, "rosina"),
    ("ISC", "Konrad\n(MARUM)", (0.055, 3.9), None, "isc"),
    ("LISST-200X", "Sequoia\nScientific", (0.001, 0.5), "none", "lisst"),
]
PLATFORMS = [("Bio-Optical Platform (BOP)", 0, 3), ("Particle camera frame", 4, 6)]
C_PART, C_IMG = "#2b6cb0", "#dd8a2e"
STEEL, DARK = "#c3c8ce", "#3a3a3a"


# ---------- simple drawings (axes coordinates: x 0-1, y 0-1.6) ----------
def box(ax, x, y, w, h, fc, r=0.03, **kw):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fc, ec=DARK, lw=0.8, **kw))


def uvp5(ax):
    ax.add_patch(Polygon([(0.45, 0.62), (0.5, 0.62), (0.32, 0.18), (0.27, 0.18)], fc=STEEL, ec=DARK, lw=0.6))
    ax.add_patch(Polygon([(0.5, 0.62), (0.55, 0.62), (0.73, 0.18), (0.68, 0.18)], fc=STEEL, ec=DARK, lw=0.6))
    box(ax, 0.36, 0.6, 0.28, 0.9, STEEL)                 # camera housing
    box(ax, 0.4, 1.47, 0.2, 0.06, "#8a2a2a", r=0.01)     # top cap
    box(ax, 0.05, 0.08, 0.32, 0.12, DARK)                # light units
    box(ax, 0.63, 0.08, 0.32, 0.12, DARK)


def uvp6(ax):
    ax.plot([0.49, 0.49, 0.84, 0.84], [1.5, 1.56, 1.2, 0.3], c="k", lw=0.9)   # cable to light unit
    ax.add_patch(Polygon([(0.5, 1.0), (0.58, 1.0), (0.76, 0.3), (0.68, 0.3)], fc="#f2f0ea", ec=DARK, lw=0.6))
    box(ax, 0.3, 0.8, 0.28, 0.6, STEEL)                  # camera housing
    for y in (0.95, 1.02):
        ax.add_patch(Rectangle((0.28, y), 0.32, 0.03, fc="#f2c200", ec="none"))
    box(ax, 0.36, 1.4, 0.06, 0.12, "#3c9a4a", r=0.01)    # connectors
    box(ax, 0.46, 1.4, 0.06, 0.1, "#2f6fc0", r=0.01)
    box(ax, 0.58, 0.05, 0.28, 0.25, "#dfe6ec")           # light unit (window)
    ax.add_patch(Rectangle((0.58, 0.05), 0.28, 0.05, fc=STEEL, ec=DARK, lw=0.6))


def shadowgraph(ax, gap, light, frame):
    """camera and backlight facing each other; sampled volume in between"""
    y = 0.75
    if frame:
        ax.add_patch(Rectangle((0.08, 0.3), 0.84, 0.95, fc="none", ec="#7a7a7a", lw=1.5))
    x0 = 0.5 - gap / 2
    box(ax, 0.12, y - 0.12, x0 - 0.12, 0.24, STEEL)               # camera
    box(ax, x0 + gap, y - 0.12, 0.88 - x0 - gap, 0.24, STEEL)     # light
    ax.add_patch(Rectangle((x0, y - 0.07), gap, 0.14, fc=light, alpha=0.35, ec="none"))
    ax.add_patch(Ellipse((x0 + gap, y), 0.03, 0.18, fc=light, ec=DARK, lw=0.5))


def pisco(ax):
    shadowgraph(ax, 0.5, "#9fd3ff", frame=False)


def rosina(ax):
    shadowgraph(ax, 0.22, "#fff3a0", frame=True)


def isc(ax):
    shadowgraph(ax, 0.3, "#ff6b6b", frame=True)


def cpics(ax):
    box(ax, 0.38, 0.4, 0.24, 1.0, STEEL)
    ax.add_patch(Ellipse((0.5, 0.4), 0.36, 0.1, fc="#9fd3ff", ec=DARK, lw=0.8))   # ring light


def lisst(ax):
    box(ax, 0.42, 0.75, 0.16, 0.75, STEEL)
    box(ax, 0.42, 0.1, 0.16, 0.45, STEEL)
    ax.add_patch(Rectangle((0.48, 0.55), 0.04, 0.2, fc="#e53e3e", alpha=0.7, ec="none"))   # laser path
    ax.add_patch(Rectangle((0.445, 0.55), 0.015, 0.2, fc="#7a7a7a", ec="none"))           # side strut


DRAW = dict(uvp5=uvp5, uvp6=uvp6, pisco=pisco, cpics=cpics, rosina=rosina, isc=isc, lisst=lisst)

# ---------- layout ----------
n = len(INSTRUMENTS)
fig = plt.figure(figsize=(7.1, 5.6))
gs = fig.add_gridspec(2, n, height_ratios=[1.25, 2], hspace=0.3, wspace=0, left=0.12, right=0.99, top=0.92, bottom=0.1)

for i, (name, ref, part, img, d) in enumerate(INSTRUMENTS):
    a = fig.add_subplot(gs[0, i])
    a.set_xlim(0, 1)
    a.set_ylim(0, 1.6)
    a.axis("off")
    DRAW[d](a)
    a.text(0.5, -0.12, name, ha="center", va="top", weight="bold", fontsize=8, transform=a.transData)
    a.text(0.5, -0.32, ref, ha="center", va="top", fontsize=6, style="italic", transform=a.transData)

for label, i0, i1 in PLATFORMS:   # platform brackets above the drawings
    x0 = gs[0, i0].get_position(fig).x0 + 0.01
    x1 = gs[0, i1].get_position(fig).x1 - 0.01
    fig.add_artist(plt.Line2D([x0, x1], [0.955, 0.955], c="k", lw=0.8))
    fig.text((x0 + x1) / 2, 0.965, label, ha="center", fontsize=8)

ax = fig.add_subplot(gs[1, :])
ax.set_yscale("log")
ax.set_ylim(5e-4, 150)
ax.set_xlim(-0.5, n - 0.5)
TOP = 40   # where open-ended bars stop


def bar(x, rng, c):
    if rng is None:
        ax.text(x, 0.01, "?", ha="center", fontsize=11, color=c, weight="bold")
    elif rng == "none":
        ax.text(x, 0.01, "–", ha="center", fontsize=11, color="0.5")
    else:
        lo, hi = rng
        ax.bar(x, (hi or TOP) - lo, bottom=lo, width=0.28, color=c, alpha=1 if hi else 0.55)
        if hi is None:
            ax.annotate("", (x, TOP * 2), (x, TOP), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.2))


for i, (_, _, part, img, _) in enumerate(INSTRUMENTS):
    bar(i - 0.16, part, C_PART)
    bar(i + 0.16, img, C_IMG)

ax.set_xticks([])
ax.set_ylabel("Size (ESD)")
ax.set_yticks([1e-3, 1e-2, 1e-1, 1, 10, 100], ["1 µm", "10 µm", "100 µm", "1 mm", "1 cm", "10 cm"])
ax.grid(axis="y", which="major", lw=0.4, alpha=0.5)
for x in np.arange(0.5, n - 1, 1):
    ax.axvline(x, c="0.85", lw=0.6)
ax.bar(0, 0, color=C_PART, label="particles (size spectra)")
ax.bar(0, 0, color=C_IMG, label="images (stored for classification)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), fontsize=7, frameon=False, ncol=2)
ax.text(n - 0.55, 7e-4, "arrow: upper limit set by field of view", ha="right", fontsize=6, color="0.4")

fig.savefig("plots/Fig2_instruments.png", dpi=300)
fig.savefig("plots/Fig2_instruments.pdf")
plt.show()

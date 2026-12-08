"""Fig. 2: particle and image size ranges (ESD) of the optical instruments on HE570.

Size ranges in mm. hi = None: upper limit open (set by field of view).
None: not yet known (drawn as '?'); "none": not applicable. Edit INSTRUMENTS to update.
"""
import os
import matplotlib.pyplot as plt
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # run from parent folder of scripts/

INSTRUMENTS = [  # name, particles (lo, hi), images (lo, hi)
    ("UVP5-HD", (0.1, 2.66), (0.6, None)),
    ("UVP6-HF/LF", (0.1, 2.0), (0.62, None)),
    ("PIScO", (0.1, None), None),
    ("CPICS", None, None),
    ("LISST-200X", (0.001, 0.5), "none"),
    ("ROSINA", (0.035, 3.9), None),
    ("ISC", (0.055, 3.9), None),
]
PLATFORMS = [("Bio-Optical Platform (BOP)", 0, 4), ("Particle camera frame", 5, 6)]
C_PART, C_IMG = "#2b6cb0", "#dd8a2e"
TOP = 40   # where open-ended bars stop (mm)

fig, ax = plt.subplots(figsize=(7.1, 4.2))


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


for i, (name, part, img) in enumerate(INSTRUMENTS):
    bar(i - 0.16, part, C_PART)
    bar(i + 0.16, img, C_IMG)

n = len(INSTRUMENTS)
ax.set_yscale("log")
ax.set_ylim(5e-4, 150)
ax.set_xlim(-0.5, n - 0.5)
ax.set_xticks(range(n), [i[0] for i in INSTRUMENTS], fontsize=8, weight="bold")
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Size (ESD)")
ax.set_yticks([1e-3, 1e-2, 1e-1, 1, 10, 100], ["1 µm", "10 µm", "100 µm", "1 mm", "1 cm", "10 cm"])
ax.grid(axis="y", lw=0.4, alpha=0.5)
for x in range(n - 1):
    ax.axvline(x + 0.5, c="0.85", lw=0.6)

for label, i0, i1 in PLATFORMS:   # platform brackets above the plot
    ax.annotate("", (i0 - 0.4, 1.04), (i1 + 0.4, 1.04), xycoords=("data", "axes fraction"),
                arrowprops=dict(arrowstyle="-", lw=0.8))
    ax.text((i0 + i1) / 2, 1.06, label, ha="center", fontsize=8, transform=ax.get_xaxis_transform())

ax.bar(0, 0, color=C_PART, label="particles (size spectra)")
ax.bar(0, 0, color=C_IMG, label="images (stored for classification)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=7, frameon=False, ncol=2)
ax.text(n - 0.55, 7e-4, "arrow: upper limit set by field of view", ha="right", fontsize=6, color="0.4")

fig.savefig("plots/Fig2_size_ranges.png", dpi=300, bbox_inches="tight")
fig.savefig("plots/Fig2_size_ranges.pdf", bbox_inches="tight")
plt.show()

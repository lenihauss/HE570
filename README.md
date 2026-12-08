# HE570 particle camera comparison

Code and data for a manuscript comparing in situ particle cameras and a laser diffraction sensor
deployed side by side during RV *Heincke* cruise **HE570** (March 2021) in two Norwegian fjords,
**Masfjorden** and **Lurefjorden**. Target journal: *Ocean Science*.

Instruments compared (all on the same profiling frame / casts):

| Instrument | Type | Data folder |
|---|---|---|
| UVP5-HD (sn 204) | Underwater Vision Profiler | `data/UVP5_detailed` ([EcoTaxa project 4105](https://ecotaxa.obs-vlfr.fr/prj/4105)) |
| UVP6-HF (sn 000012) | Underwater Vision Profiler | `data/UVP6hf_detailed` ([EcoTaxa project 4515](https://ecotaxa.obs-vlfr.fr/prj/4515)) |
| PIScO | Plankton imaging system | `data/PISCO` |
| ROSINA | Particle camera | `data/ROSINA` |
| ISC | In situ camera | `data/ROSINA/ISC-*` |
| LISST-200X | Laser diffraction | `data/LISST` |
| CPICS | Plankton camera | `data/CPICS` |

The particle data are binned in 5 m depth bins and compared as normalized biovolume size spectra
(NBSS, following PSSdb; Dugenne et al., 2024), spectral slopes and particulate organic carbon (POC).

## Figures

### Fig. 1 – Study area
Masfjorden and Lurefjorden with 50 m bathymetry and an overview inset. `scripts/0_HE570_map.py`

![Fig. 1](plots/Fig1_map.png)

### Fig. 2 – Size ranges of the instruments
Size ranges (ESD) covered by each instrument. `scripts/0b_HE570_size_ranges.py`

![Fig. 2](plots/Fig2_size_ranges.png)

### Fig. 3 – Hydrography
Mean (±SD) CTD profiles at the central stations of Masfjorden (A) and Lurefjorden (B). `scripts/0c_HE570_CTD_profiles.py`

![Fig. 3](plots/Fig3_CTD_profiles.png)

### Fig. 4 – Size spectra at 80 m
NBSS of all instruments in the 80–85 m depth bin at both stations. `scripts/0d_HE570_NBSS.py`

![Fig. 4](plots/Fig4_NBSS_80m.png)

### Fig. 5 – NBSS slopes
Profiles of the spectral slopes per instrument. `scripts/0d_HE570_NBSS.py`

![Fig. 5](plots/Fig5_NBSS_slopes.png)

### Fig. 6 – POC
POC content and flux estimated from the particle size spectra (Kriest, 2002; Kiko et al., 2017). `scripts/0d_HE570_NBSS.py`

![Fig. 6](plots/Fig6_POC.png)

Slopes, POC and fit statistics for each cast and depth bin are in `results/NBSS_slopes_POC.csv`.

## Repository structure

```
scripts/   figure scripts (run from anywhere; they switch to the repo folder)
data/      input data per instrument, CTD and map data
plots/     manuscript figures (Fig1–Fig6, png + pdf)
results/   output tables
old/       earlier exploratory scripts and figures (kept for reference, not maintained)
```

## How to run

```
pip install -r requirements.txt
python scripts/0_HE570_map.py
python scripts/0b_HE570_size_ranges.py
python scripts/0c_HE570_CTD_profiles.py
python scripts/0d_HE570_NBSS.py
```

Files not in git (download first):
- **CTD**: HE570 CTD data from PANGAEA (https://doi.pangaea.de/10.1594/PANGAEA.931411), saved as tab-delimited text to `data/CTD/HE570-ctd.tab`.
- **Bathymetry** (only needed to re-clip the map grid): 50 m grid `B1008_grid50_utm33.xyz` (159 MB; SOURCE TO BE ADDED) in `data/map/`, clipped with `data/map/prepare_bathymetry.py`. The clipped grid used for Fig. 1 is in the repo.

Coastlines: GSHHG v2 (Wessel & Smith, 1996).

## Related work

The UVP6-LF time series from the surface-tethered drifting trap moorings are analysed separately
for a second HE570 paper on zooplankton and the biological carbon pump.

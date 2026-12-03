# HE570 Particle Comparison

## Figure 1 (map)
Run `0_HE570_map.py` -> `plots/Fig1_map.png/.pdf`.
- Coastlines: GSHHG v2 (Wessel & Smith 1996), clipped in `map/coast_*.json`
- Bathymetry: 50 m grid `B1008_grid50_utm33.xyz` (UTM33, not in git, 159 MB; SOURCE TO BE ADDED), clipped to `map/bathymetry_B1008_clip.npz` with `map/prepare_bathymetry.py`

## Task 1
Prepare all particle abundance data in 5m depth bins and size bins (ESD).

## Task 2
Plot particle abundance profile (5m depth bins) at the central stations in Masfjord and Lurefjord

## Task 3
Plot all camera-derived particle abundance spectra (in the same place, e.g. same depth bin and location, closest timestamp) in one plot to determine cutoffs.
## Task 1
Done for UVP5 and UVP6, available on Ecopart and exported in this Repo.
Done for PiSCO, ROSINA, ISC, LISST (partily not binned, but code to do so in this Repo).
## Task 2
### UVP5HD
The UVP5HD (serial number 204, Picheral et al., 2010) was running without errors on all BOP profiles. The resulting particle and image data were processed and imported to Ecopart (https://ecotaxa.obs-vlfr.fr/part/) and Ecotaxa (https://ecotaxa.obs-vlfr.fr/prj/4105), respectively. 

![](./plots/1_particle_profile_UVP5.png)

UVP5 profiles in three size classes in Masfjord (left) and Lurefjord (right) -- not smallest seems to include cutoff (too low)

### UVP6hf
The UVP6hf (serial number sn00012, Picheral et al., 2021) was running without errors on all BOP profiles. The resulting particle and image data were processed and imported to Ecopart (https://ecotaxa.obs-vlfr.fr/part/) and Ecotaxa (https://ecotaxa.obs-vlfr.fr/prj/4515), respectively. 

![](./plots/1b_particle_profile_UVP6hf.png)

UVP6 profiles in three size classes in Masfjord (left) and Lurefjord (right)-- note smallest seems more realistic

## Task 2
![](./plots/3_detailed_particle_spectrum.png)
UVP5 spectrum
![](./plots/3_UVP6hf_detailed_particle_spectrum.png)
UVP6 spectrum




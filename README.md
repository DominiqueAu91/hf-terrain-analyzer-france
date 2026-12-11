# HF Terrain Analyzer - France

HFTA-grade terrain analysis for horizontally polarised HF antennas anywhere in metropolitan France. One HTML file, no install.

**Live:** https://dominiqueau91.github.io/hf-terrain-analyzer-france/

- Pick the QTH on an IGN map, or by place name, Maidenhead locator or lat/lon.
- The page fetches 148-point elevation profiles (IGN RGE ALTI) every 1, 2 or 5 degrees out to 2–8 km, through the Géoplateforme altimetry API (batches of 4,800 points, about one call per second).
- Each profile runs through a JavaScript port of the HFTA engine (OpenYTWCore from openHFTA): direct and reflected rays, UTD edge diffraction, double diffraction and reflection–diffraction paths.
- Outputs: terrain gain vs flat ground by azimuth (polar rose and a fan on the map); the elevation pattern and terrain profile for any azimuth; a table of terrain gain per band for eight DX regions plus the Japan and VK/ZL long paths; VOACAP-style propagation wheels that include the terrain; `.PRO` export for the original HFTA.

## Use

Open the live page above, or download `index.html` and open it in a current browser (Chrome, Edge, Firefox, Safari), straight from disk or from any static host. You need an internet connection: maps, elevations and space weather load live.

## Validation of the engine

The JavaScript core was compared with openHFTA's Fortran core, built with the project's own compiler flags. The comparison covered the 80 test profiles shipped with openHFTA, each with six configurations: dipole, 2-, 3-, 4- and 5-element Yagis, stacks of up to three antennas, one out-of-phase stack, and 3.6 to 28.4 MHz. That is 480 patterns of 140 points each. The largest difference was 0.002 dB.

HFTA's line-of-sight tests compare a ray with the very terrain vertex it is aimed at, so rounding at the millimetre level can switch whole ray families on or off. The port therefore rounds to single precision at every assignment, as the original REAL*4 code does. The same port run in double precision differs from HFTA by several dB at some angles, and by much more inside nulls.

## Limits

- Horizontal polarisation only, as in HFTA. No vertical antennas.
- Each azimuth is a 2-D cut. One ground type per run. No Earth curvature. Terrain beyond the profile radius is ignored.
- Antenna elevation patterns are HFTA's built-in templates. The Yagi is assumed to point along every azimuth analysed.
- UTD is asymptotic. On 80 and 60 m, with low antennas, HFTA's own documentation warns of diffraction artefacts on steep upslopes.
- Points with no IGN data (sea, outside France) are held at the last valid height.
- Takeoff-angle bands come from F2 hop geometry (one and two hops, F2 layer at 300 km), not from the ARRL angle-of-arrival statistics.
- The propagation model is simplified (foF2 by hour and season, D-layer absorption, auroral loss with K, P.372-type noise). Use it to compare sites and antennas, and confirm with VOACAP.

## Credits and licences

- Terrain engine: port of OpenYTWCore from openHFTA (RioDXGroup), 0BSD. openHFTA is a reimplementation of HFTA by R. Dean Straw, N6BV (SK).
- Propagation model and wheel display: adapted from Chichijima DX Site Analyzer, © 2026 DS1TUW and contributors, MIT licence.
- Elevation, maps, aerial photos and shaded relief: IGN Géoplateforme (Licence Ouverte Etalab 2.0), loaded live, not bundled. Credit: "Source: IGN – Géoplateforme".
- Space weather: NOAA SWPC.
- Map library: Leaflet (BSD-2-Clause), loaded from cdnjs.

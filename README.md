# NGC 315 (0055+300) 15 GHz VLBA Jet Collimation Analysis
![Python](https://img.shields.io/badge/Python-3.10%2B-blue?logo=python&logoColor=white)
![Astropy](https://img.shields.io/badge/Astropy-FITS%20%26%20Units-orange)
![SciPy](https://img.shields.io/badge/SciPy-Curve%20Fitting-8CAAE6?logo=scipy&logoColor=white)
![License](https://img.shields.io/badge/Copyright-2026%20Saran%20Kumar-lightgrey)


A quantitative radio-interferometric astrophysics pipeline in Python that reproduces the 15 GHz jet collimation power-law fits of Boccardi et al. (2020) and Park et al. (2021) for the giant radio galaxy NGC 315 (0055+300) using 15.35 GHz VLBA observations.

<p align="center">
  <img src="https://github.com/user-attachments/assets/a78130d5-3e45-4ae6-8ec8-05ced780597e" alt="Jet image for difference Frequency" width="600"/>
  <br>
  <em>Jongho Park et al 2021 (Figure 1).</em>
</p>

---

## Overview & Scientific Motivation

Active Galactic Nuclei (AGN) launch relativistic plasma jets from the vicinity of supermassive black holes ($M_{\text{BH}} \approx 1.6\text{–}2.0 \times 10^9\,M_\odot$ in NGC 315). Mapping how the intrinsic jet width $W$ scales with distance $z$ from the core ($W \propto z^k$) reveals the physical mechanism confining and accelerating the outflow:
* **Parabolic Collimation ($k \approx 0.5$):** External ambient gas pressure confinement within the jet acceleration zone.
* **Conical Expansion ($k \approx 1.0$):** Free ballistic expansion once the jet decouples from external pressure gradients further downstream.

This repository implements an end-to-end FITS analysis pipeline to extract transverse intensity slices, deconvolve instrumental beam broadening, detect local recollimation features, and fit a broken power-law collimation profile.

---

## Methodology & Pipeline Architecture

1. **Dynamic FITS Calibration (`astropy.io.fits`, `astropy.units`):**
   * Extracts pixel scale (`CDELT2` $\rightarrow 0.05\text{ mas/px}$), circular restoring beam size (`BMAJ` $\rightarrow 0.7375\text{ mas}$ FWHM), core reference pixel (`CRPIX1`), and map thermal noise (`NOISE` $\approx 0.56\text{ mJy/beam}$) directly from the FITS header.
   * Converts projected angular distances (`mas`) into physical scales ($1\text{ mas} \approx 0.33\text{ pc}$ projected at $z_{\text{cosmo}} = 0.0165$)
2. **SNR-Gated Transverse Gaussian Profiling (`scipy.optimize.curve_fit`):**
   * Steps downstream from the radio core (`CRPIX1`) along the jet spine while peak slice intensity exceeds a **$5\sigma_{\text{rms}}$** signal-to-noise threshold (truncating cleanly at $z \approx 6.15\text{ mas}$ before thermal noise degrades the fit).
   * Fits 1D Gaussian profiles to each transverse slice to measure observed standard deviation ($\sigma$) and $\text{FWHM} = 2\sqrt{2\ln 2}\,\sigma$ with propagated $1\sigma$ parameter uncertainties.
3. **Beam Deconvolution & Resolution Filtering:**
   * Removes finite restoring-beam convolution in quadrature to recover the intrinsic jet width:

     $`W(z) = \sqrt{\text{FWHM}_{\text{obs}}(z)^2 - \text{FWHM}_{\text{beam}}^2}`$
   * Excludes the unresolved inner core region where core-jet blending artificially flattens the profile.
4. **Piecewise Broken Power-Law Regression:**
   * Fit $W(z) = W_0 z^k$ across the inner collimation zone ($z < 3.2\text{ mas}$) and a normalized power law $W(z) = W_b (z / z_b)^{k_2}$ downstream of the recollimation plateau ($z > 4.2\text{ mas}$).

---

## Key Results & Comparison with Literature

| Metric / Feature | This Work (15.35 GHz VLBA) | Published Literature (Boccardi et al. 2021; Park et al. 2021) | Physical Interpretation |
| :--- | :--- | :--- | :--- |
| **Inner Collimation Index ($k_1$)** | **$0.61 \pm 0.01$** $(z < 3.2\text{ mas}\sim 1.04\text{ pc})$ | **$0.45\text{–}0.58$** (sub-pc to $\sim 1.5\text{ pc}$) | Confirms quasi-parabolic pressure collimation in the inner jet. |
| **Recollimation Plateau** | **$z \approx 3.2\text{–}4.2\text{ mas}$** $(\sim 1.04\text{–}1.37\text{ pc}$ proj.) | Local width stagnation at $\sim 0.6\text{–}1.7\text{ pc}$ proj. | Standing recollimation shock where ambient pressure temporarily stops expansion. |
| **Post-Shock / Outer Index ($k_2$)** | **$1.11 \pm 0.02$** $(z > 4.2\text{ mas}\sim 1.37\text{ pc})$ | **$0.85\text{–}1.05$** (downstream transition) | Rapid expansion approaching conical geometry after exiting the shock plateau. |

![results](Collimation.png)
---

## Tech Stack & Dependencies

* **Python 3.10+**
* **Astropy** (`astropy.io.fits`, `astropy.units`) — Astronomical FITS I/O and angular-to-physical unit conversions
* **SciPy** (`scipy.optimize.curve_fit`, `scipy.stats.norm`) — Non-linear least-squares Gaussian & power-law fitting
* **NumPy** — Vectorized array slicing, quadrature deconvolution, and error propagation
* **Matplotlib** — Multi-panel log-log diagnostic visualization

---
## Repository Structure
```
Black-Hole-Jet/
├── data/
│   └── 0055+300rot.fits      # Rotated 15.35 GHz VLBA FITS map (jet aligned along x-axis)
├── jet_collimation.py        # Main slicing, deconvolution & power-law fitting pipeline
├── Collimation.png           # Generated 3-panel collimation diagnostic plot
├── Readme.md                 # Readme file
├── LICENSE.md                # MIT License
└── requirements.txt          # Python dependencies
```

## Quickstart

```bash
# 1. Clone the repository
git clone https://github.com/RanDough/Black-Hole-Jet
cd Black-Hole-Jet

# 2. Install dependencies
pip install -r requirements.txt

# 3. Run the collimation analysis pipeline
python jet_collimation.py
```


## References
1. Boccardi, B., Perucho, M., Casadio, C., Grandi, P., Macconi, D., Torresi, E., Pellegrini, S., Krichbaum, T. P., Kadler, M., Giovannini, G., Karamanavis, V., Ricci, L., Madika, E., Bach, U., Ros, E., Giroletti, M., & Zensus, J. A. (2020). Jet collimation in NGC 315 and other nearby AGN (2012.14831v1). https://doi.org/10.1051/0004-6361/202039612
2. Park, J., Hada, K., Nakamura, M., Asada, K., Zhao, G., & Kino, M. (2021). Jet collimation and acceleration in the giant radio galaxy NGC 315. The Astrophysical Journal, 909(1), 76. https://doi.org/10.3847/1538-4357/abd6ee
3. Janssen, M., Falcke, H., Kadler, M., Ros, E., Wielgus, M., Akiyama, K., Baloković, M., Blackburn, L., Bouman, K. L., Chael, A., Chan, C., Chatterjee, K., Davelaar, J., Edwards, P. G., Fromm, C. M., Gómez, J. L., Goddi, C., Issaoun, S., Johnson, M. D., … van Bemmel, I. (2021). Event horizon telescope observations of the jet launching and collimation in centaurus a. Nature Astronomy, 5(10), 1017–1028. https://doi.org/10.1038/s41550-021-01417-w

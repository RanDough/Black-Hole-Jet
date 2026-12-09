# NGC 315 (0055+300) 15 GHz VLBA Jet Collimation Analysis
![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python&logoColor=white)
![Astropy](https://img.shields.io/badge/Astropy-FITS%20%26%20Units-orange)
![SciPy](https://img.shields.io/badge/SciPy-Curve%20Fitting-8CAAE6?logo=scipy&logoColor=white)
![License](https://img.shields.io/badge/Copyright-2026%20Saran%20Kumar-lightgrey)

This is an attempt and successful reproduction of the Power Fit obtained by B. Boccardi 2021 and Jongho Park 2021 for NGC 315 Jet at 15GHz.

This is quantitative radio-interferometric astrophysics pipeline in Python that measures the transverse width profile and collimation geometry of the relativistic jet in the giant radio galaxy **NGC 315 (0055+300)** using 15.35 GHz Very Long Baseline Array (VLBA) observations.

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
   * Converts projected angular distances (`mas`) into physical scales ($1\text{ mas}. 
2. **SNR-Gated Transverse Gaussian Profiling (`scipy.optimize.curve_fit`):**
   * Steps downstream from the radio core (`CRPIX1`) along the jet spine while peak slice intensity exceeds a **$5\sigma_{\text{rms}}$** signal-to-noise threshold (truncating cleanly at $z \approx 6.15\text{mas}$ before thermal noise degrades the fit).
   * Fits 1D Gaussian profiles to each transverse slice to measure observed standard deviation ($\sigma$) and $\text{FWHM} = 2\sqrt{2\ln 2}\,\sigma$ with propagated $1\sigma$ parameter uncertainties.
3. **Beam Deconvolution & Resolution Filtering:**
   * Removes finite restoring-beam convolution in quadrature to recover the intrinsic jet width:
     $$W(z) = \sqrt{\text{FWHM}_{\text{obs}}(z)^2 - \text{FWHM}_{\text{beam}}^2}$$
   * Excludes the unresolved inner core region where core-jet blending artificially flattens the profile.
4. **Continuous Broken Power-Law Regression:**
   * Fit $W(z) = W_0 z^k$ across the inner collimation zone ($z < 3.2\text{ mas}$) and a normalized power law $W(z) = W_b (z / z_b)^{k_2}$ downstream of the recollimation plateau ($z > 4.2\text{ mas}$).

---

## Key Results & Comparison with Literature

| Metric / Feature | This Work (15.35 GHz VLBA) | Published Literature (Boccardi et al. 2021; Park et al. 2021) | Physical Interpretation |
| :--- | :--- | :--- | :--- |
| **Inner Collimation Index ($k_1$)** | **$0.61 \pm 0.01$** ($z < 3.2\text{ mas}$) | **$0.50\text{–}0.60$** (sub-pc to $\sim 1.5\text{ pc}$) | Confirms quasi-parabolic MHD/pressure collimation in the inner jet. |
| **Recollimation Plateau** | **$z \approx 3.2\text{–}4.2\text{ mas}$** ($\sim 1.1\text{–}1.5\text{ pc}$ proj.) | Local width stagnation at $\sim 1\text{–}2\text{ pc}$ | Standing recollimation shock where ambient pressure temporarily halts lateral expansion. |
| **Post-Shock / Outer Index ($k_2$)** | **$1.11 \pm 0.02$** ($z > 4.3\text{ mas}$) | **$0.85\text{–}1.05$** (downstream transition) | Rapid re-expansion approaching conical geometry after exiting the shock plateau. |
---

## Tech Stack & Dependencies

* **Python 3.10+**
* **Astropy** (`astropy.io.fits`, `astropy.units`) — Astronomical FITS I/O and angular-to-physical unit conversions
* **SciPy** (`scipy.optimize.curve_fit`, `scipy.stats.norm`) — Non-linear least-squares Gaussian & power-law fitting
* **NumPy** — Vectorized array slicing, quadrature deconvolution, and error propagation
* **Matplotlib** — Multi-panel log-log diagnostic visualization

---

## Quickstart

```bash
# 1. Clone the repository
git clone [https://github.com/](https://github.com/)<your-username>/ngc315-jet-collimation.git
cd ngc315-jet-collimation

# 2. Install dependencies
pip install numpy scipy astropy matplotlib

# 3. Run the collimation analysis pipeline
python jet_collimation.py

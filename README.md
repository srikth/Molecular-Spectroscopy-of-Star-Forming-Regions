# Molecular Spectroscopy of Star-Forming Regions

## Overview

This project explores molecular spectroscopy in star-forming regions through the modeling and analysis of rotational transitions of carbon monoxide isotopologue C¹⁸O.

The Python implementation generates synthetic molecular emission spectra, fits spectral lines using Gaussian profiles, and applies rotational diagram analysis to estimate the physical properties of molecular gas.

The project demonstrates how molecular rotational transitions can be used to investigate the temperature and column density of astronomical environments.

## Scientific Objectives

- Model C¹⁸O rotational transitions.
- Generate synthetic molecular emission spectra.
- Analyze spectral-line profiles using Gaussian fitting.
- Calculate upper-state molecular energy levels and Einstein A coefficients.
- Estimate rotational temperature and molecular column density.
- Construct rotational diagrams.
- Investigate optical-depth and cosmic microwave background corrections.

## Methodology

### 1. Molecular Spectral Modeling

The code calculates C¹⁸O rotational transition frequencies using rotational and centrifugal distortion constants.

### 2. Synthetic Spectra Generation

Synthetic brightness-temperature spectra are generated for five rotational transitions:

- J = 1–0
- J = 2–1
- J = 3–2
- J = 4–3
- J = 5–4

Gaussian noise is added to simulate observational uncertainty.

### 3. Gaussian Line Fitting

The spectral profiles are fitted using Gaussian functions to determine line amplitudes, central velocities, and velocity dispersions.

Integrated line intensities are calculated from the fitted profiles.

### 4. Rotational Diagram Analysis

The rotational diagram method is used to estimate the excitation temperature and molecular column density from the upper-level populations.

The relationship is expressed as:

\[
\ln\left(\frac{N_u}{g_u}\right)
=
-\frac{E_u/k}{T_{\mathrm{rot}}}
+
\ln\left(\frac{N_{\mathrm{tot}}}{Q(T_{\mathrm{rot}})}\right)
\]

### 5. Physical Corrections

The implementation iteratively accounts for:

- Optical-depth effects.
- Cosmic microwave background radiation.
- Molecular partition functions.

## Results and Visualization

The program produces a six-panel scientific figure containing:

- Five modeled C¹⁸O rotational transition spectra.
- Gaussian fitted spectral profiles.
- A rotational diagram with a linear fit.

The model uses an input rotational temperature of 30 K and a column density of \(3 \times 10^{19}\,\mathrm{m}^{-2}\) to demonstrate the recovery of physical parameters.

**Note:** The current implementation generates synthetic spectra rather than processing observational telescope data.

## Technologies Used

- Python
- NumPy
- SciPy
- Matplotlib

## Installation

Clone the repository:

```bash
git clone https://github.com/srikth/Molecular-Spectroscopy-of-Star-Forming-Regions.git
```

Navigate into the project:

```bash
cd Molecular-Spectroscopy-of-Star-Forming-Regions
```

Install dependencies:

```bash
pip install numpy scipy matplotlib
```

## Running the Project

Execute the Python script:

```bash
python ain.py
```

The program displays the generated spectra and rotational diagram and saves the figure as:

```text
molecular_spectra.png
```

## Applications

This project provides a computational introduction to:

- Molecular astrophysics.
- Radio and millimeter-wave astronomy.
- Molecular line spectroscopy.
- Spectral-line modeling.
- Rotational temperature estimation.
- Column density calculations.
- Physical characterization of star-forming environments.

## Future Improvements

- Incorporate real astronomical spectral observations.
- Compare synthetic and observed molecular emission lines.
- Extend the analysis to additional molecular species.
- Investigate non-LTE excitation models.
- Explore molecular gas conditions in different star-forming environments.

## Author

**Srikth**

GitHub: https://github.com/srikth

---

*This project is intended for educational and research exploration of molecular spectroscopy and computational astrophysics.*

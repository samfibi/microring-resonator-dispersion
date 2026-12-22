# Microring Resonator Dispersion

A Python-based numerical study of dispersion in a silicon nitride (Si₃N₄) microring resonator with silica (SiO₂) cladding.

## Overview

The resonator is approximated using a symmetric slab waveguide. The effective refractive index of the fundamental TE mode is calculated by solving the waveguide's characteristic equation with the bisection method. Wavelength-dependent material refractive indices are evaluated using Sellmeier equations.

The simulation calculates:

- Effective and group refractive indices
- Group-velocity dispersion parameter
- Resonance wavelengths and frequencies
- Free spectral range (FSR)
- Second-order modal dispersion using two independent numerical approaches
- Integrated dispersion as a function of relative mode number
- Zero-dispersion core thickness at the reference wavelength

## Installation

Install the required Python packages:

```bash
pip install -r requirements.txt
```

## Running the simulation

```bash
python "lab_no_comments (1).py"
```

The script prints the numerical results and saves the integrated dispersion plot as `dint.png`.

## Parameters

The default simulation parameters can be modified directly in the Python script:

| Parameter | Default | Description |
| --- | ---: | --- |
| `d` | 0.8 µm | Core thickness |
| `R` | 100 µm | Ring radius |
| `lam` | 1.55 µm | Reference wavelength |
| `h` | 0.005 µm | Finite-difference step |
| `M` | 40 | Number of relative modes on each side of the central mode |

## Physical model

The normalized frequency and effective index of the fundamental TE mode are

$$
V = \frac{\pi d}{\lambda}\sqrt{n_{\mathrm{core}}^2-n_{\mathrm{clad}}^2},
\qquad
n_{\mathrm{eff}} = \sqrt{n_{\mathrm{core}}^2-\left(\frac{u\lambda}{\pi d}\right)^2}.
$$

Here, the transverse mode parameter $u$ satisfies

$$
u\tan(u)=\sqrt{V^2-u^2}.
$$

The group index and dispersion parameter are obtained from the wavelength derivatives of the effective index:

$$
n_g=n_{\mathrm{eff}}-\lambda\frac{dn_{\mathrm{eff}}}{d\lambda},
\qquad
D=-\frac{\lambda}{c}\frac{d^2n_{\mathrm{eff}}}{d\lambda^2}.
$$

The resonance wavelengths are determined by the condition

$$
m\lambda_m=2\pi R n_{\mathrm{eff}}(\lambda_m).
$$

The model is a simplified slab-waveguide approximation; it does not account for the full two-dimensional ring cross-section, bending losses, or coupling to a bus waveguide.

## Dependencies

- NumPy
- Matplotlib

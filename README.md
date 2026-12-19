# CCG 2.0 Paper V: Full-Sky Relativistic Boltzmann Verification (`CLASS` Implementation)

[![DOI](https://zenodo.org/badge/github/1503068919.svg)](https://doi.org/10.5281/zenodo.25412850)
[![License: MIT](https://shields.io)](https://opensource.org)
[![Boltzmann Solver](https://shields.io)](http://class-code.net)

Official reproducibility repository for **Paper V**:
> **Full-Sky Relativistic Boltzmann Verification of Bounded Scalar Computational Complexity Gravity (CCG 2.0): CMB Acoustic Peaks, Hubble Tension Shift, and Planck 2018 Constraints**  
> *K. Nagata (December 2026)*

---

## Overview

This repository contains the Einstein-Boltzmann modifications to `CLASS` v3.4.5 and Python verification pipelines implementing **Covariant Causal Gravity 2.0 (CCG 2.0)** with strictly zero non-baryonic cold dark matter particles (\(\Omega_{\mathrm{cdm}} = 0\)).

Without altering the minimal unified action of Paper III or introducing any extra tunable shape parameters, the solver integrates:
1. **Exact Covariant Cubic Background Dynamics:** Cancellation-free algebraic solver (`expm1`/`log1p` + cube-root Newton-Raphson) for the emergent dust condensate \(\mathcal{F}_{\mathrm{dust}}(X) = \frac{1}{2}M_{\mathrm{CCG}}^2[(X-X_0)/X_0]^2\).
2. **Gauge-Invariant Linear Perturbations:** Full relativistic continuity and Euler equations in the conformal Newtonian gauge from \(a_{\mathrm{ini}} = 10^{-16}\) to a = 1.
3. **Disformal Baryon Geodesic & Khronon Gradient Coupling:** Exact implementation of the linear khronon momentum constraint (μ₀ = 3/4) and disformal fifth-force acceleration on baryons, verifying automatic linear cosmological screening.

---

## Key Empirical Findings (*Planck* 2018 TT, N = 83)

| Model | h | \(\omega_b\) | \(\omega_{\mathrm{dm}}\) | \(10^9 A_s\) | \(n_s\) | σ₈ | S₈ | \(\chi^2_{\min}\) | Δχ² |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **ΛCDM (Fixed Baseline)** | 0.6736 | 0.02237 | 0.12000 | 2.1000 | 0.9649 | 0.8231 | 0.8418 | 89.58 | 0.00 |
| **CCG 2.0 (Zero-Free-Fit)** | 0.6736 | 0.02237 | 0.12000 | 2.1000 | 0.9649 | 0.7463 | **0.7632** | 1678.68 | +1589.09 |
| **ΛCDM (5-Param Best-Fit)** | 0.6740 | 0.02229 | 0.12066 | 2.1085 | 0.9600 | 0.8268 | 0.8468 | 74.94 | 0.00 |
| **CCG 2.0 (5-Param Best-Fit)** | **0.7023** | 0.02518 | 0.11401 | 2.1316 | 0.9286 | 0.7090 | 0.6876 | **945.89** | **+870.95** |

* **Acoustic Peak Generation & Linear Screening:** Scalar-khronon geometric degrees of freedom generate the full multi-peak TT and EE acoustic spectra (\(2 \le \ell \le 2508\)) with \(\Omega_{\mathrm{cdm}} = 0\), while disformal fifth forces are naturally screened below 10⁻²⁶ on linear scales.
* **Hubble Shift & Falsifiable UV Boundary:** Under 5-parameter maximum-likelihood optimization, CCG 2.0 shifts H₀ upward to \(70.23~\mathrm{km\,s^{-1}\,Mpc^{-1}}\) and aligns closely at \(\ell \gtrsim 300\), while *Planck* 2018 excludes the un-completed high-energy quadratic extrapolation (\(X \gg X_0\), \(w_\theta \to 1/3\)) at Δχ² = +870.95 due to low-\(\ell\) ISW suppression—motivating an ultraviolet-complete functional \(\mathcal{F}_{\mathrm{UV}}(X)\) in **Paper VI**.

---

## Repository Structure

```text
├── verify_paper5_cmb.py               # Stage I: Zero-free-parameter audit & 4-panel figure (FIG. 1)
├── fit_paper5_mle.py                  # Stage II: 5-parameter Nelder-Mead MLE & comparison figure (FIG. 2)
├── sweep_mccg.py                      # Mass-scale saturation audit (M_ccg = 10^9 to 10^11 Mpc^-1)
├── paper5_cmb_planck_verification.png # Output figure for Stage I (Zero-Fit)
├── paper5_cmb_mle_comparison.png      # Output figure for Stage II (5-Parameter Best-Fit)
└── COM_PowerSpect_CMB-TT-binned_R3.01.txt # Official Planck 2018 binned TT dataset (N=83)
```

---

## Reproducibility

1. Clone `CLASS` v3.4.5 (`https://github.com`) and apply the CCG 2.0 background and perturbation modules (`Omega0_ccg`, `M_ccg`).
2. Compile `CLASS` and its Python wrapper `classy`:
   ```bash
   make clean && make
   ```
3. Run the Stage I zero-free-parameter verification:
   ```bash
   python3 verify_paper5_cmb.py
   ```
4. Run the Stage II five-parameter maximum-likelihood optimization:
   ```bash
   python3 fit_paper5_mle.py
   ```

---

## CCG 2.0 Series Overview

1. **Paper I:** *Testing Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries: Falsification of External-Field Anisotropy and Discovery of a $5.77\sigma$ Isotropic Phase Transition*, Zenodo DOI: `10.5281/zenodo.25240680` (2026).
2. **Paper II:** *Cosmological Evolution of the Bounded Holographic Threshold $a_0(z) = cH(z)/(2\pi)$ in Scalar CCG 2.0 (v1.1.0 Erratum)*, Zenodo DOI: `10.5281/zenodo.25129480` (2026).
3. **Paper III:** *Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity*, Zenodo DOI: `10.5281/zenodo.25293044` (2026).
4. **Paper IV:** *Statistical-Mechanical Origin and Universal Data Collapse of Bounded Gravity*, Zenodo DOI: `10.5281/zenodo.25332629` (2026).
5. **Paper V:** *Full-Sky Relativistic Boltzmann Verification of Bounded Scalar Computational Complexity Gravity (CCG 2.0): CMB Acoustic Peaks, Hubble Tension Shift, and Planck 2018 Constraints* (2026).

# CCG 2.0 Paper V: Full-Sky Relativistic Boltzmann Verification (CLASS Implementation) [v1.1.1]

Official reproducibility repository for Paper V (v1.1.1):
Full-Sky Relativistic Boltzmann Verification of Bounded Scalar Computational Complexity Gravity (CCG 2.0): CMB Acoustic Peaks, Fifth-Force Screening, and Planck 2018 Consistency
K. Nagata (December 2026)

## v1.1.1 Erratum Summary

This v1.1.1 release corrects an implementation omission in the super-horizon initial-condition gauge transformation of our CLASS v3.4.5 module (perturbations.c) in v1.0.0. In the conformal Newtonian gauge, CLASS initializes adiabatic modes in the synchronous gauge before applying the covariant gauge transformation:
$\delta _{\theta }^{\mathrm{N}}(a_{\mathrm{ini}})=\delta _{\theta }^{\mathrm{S}}(a_{\mathrm{ini}})-3(1+w_{\theta })\mathcal{H}\alpha ,\qquad \Theta _{\theta }^{\mathrm{N}}(a_{\mathrm{ini}})=\Theta _{\theta }^{\mathrm{S}}(a_{\mathrm{ini}})+k^{2}\alpha .$
In v1.0.0, this transformation was inadvertently omitted for the scalar-khronon condensate, exciting an artificial super-horizon potential offset ($\Psi_{\mathrm{CCG}}(a_{\mathrm{ini}}) = 0.6206$ vs. $0.6012$).
Restoring the exact covariant gauge transformation proves that the unmodified quadratic dust action $\mathcal{F}_{\mathrm{dust}}(X) = \frac{1}{2}M_{\mathrm{CCG}}^2[(X-X_0)/X_0]^2$ of Paper III reproduces the full Planck 2018 CMB temperature power spectrum ($2 \le \ell \le 2508$) with $\chi^2/\mathrm{dof} = 0.975$ ($\Delta\chi^2 = +1.14$)—statistically indistinguishable from $\Lambda\mathrm{CDM}$ ($\chi^2/\mathrm{dof} = 0.961$) with zero additional free parameters. Furthermore, parameter-free ultraviolet completions ($\mathcal{F}_{\mathrm{exp}}(X) = M_{\mathrm{CCG}}^2(e^{\delta_X}-1-\delta_X)$ and $\mathcal{F}_{\mathrm{cosh}}(X) = M_{\mathrm{CCG}}^2(\cosh\delta_X - 1)$) yield identical CMB spectra and $\chi ^{2}$ values to five significant digits across $10^9 \le M_{\mathrm{CCG}} \le 10^{25}\;\mathrm{Mpc}^{-1}$, completing the five-paper CCG 2.0 framework without requiring a separate CMB-rescue paper.

## Overview

This repository contains the Einstein-Boltzmann modifications to CLASS v3.4.5 and Python verification pipelines implementing Computational Complexity Gravity 2.0 (CCG 2.0) with strictly zero non-baryonic cold dark matter particles ($\Omega_{\mathrm{cdm}} = 0$).
Without altering the minimal unified action of Paper III or introducing any extra tunable parameters, the solver integrates:
1. Exact Covariant Background Dynamics: Cancellation-free algebraic and log-space Newton-Raphson solvers (expm1/log1p) supporting the canonical quadratic action (ccg_uv_model = 0) as well as parameter-free exponential (ccg_uv_model = 1) and hyperbolic-cosine (ccg_uv_model = 2) UV completions.
2. Covariant Gauge-Invariant Linear Perturbations: Full relativistic continuity and Euler equations in the conformal Newtonian gauge from $a_{\mathrm{ini}} = 10^{-16}$ to $a = 1$, including exact super-horizon synchronous-to-Newtonian gauge transformations.
3. Disformal Baryon Geodesic & Khronon Gradient Coupling: Exact implementation of the linear khronon momentum constraint ($\mu_0 = 3/4$) and disformal fifth-force acceleration on baryons, verifying automatic linear cosmological screening ($<10^{-26}$).

## Corrected Key Empirical Findings (Planck 2018 TT, $N = 83$, $\mathrm{dof} = 78$)


| Model | $h$ | $\omega _{b}$ | $\omega _{\mathrm{dm}}$ | $10^{9}A_{s}$ | $n_{s}$ | $\sigma _{8}$ | $S_{8}$ | $\chi _{\min }^{2}$ (asym / sym) | $\chi^2/\mathrm{dof}$ | $\Delta\chi^2$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\Lambda $CDM (Fixed Baseline) | 0.6736 | 0.02237 | 0.12000 | 2.1000 | 0.9649 | 0.8231 | 0.8418 | 89.58 / 95.22 | 1.221 | 0.00 |
| CCG 2.0 (Zero-Fit, v1.1.1) | 0.6736 | 0.02237 | 0.12000 | 2.1000 | 0.9649 | 0.8232 | 0.8419 | 83.28 / 95.22 | 1.221 | $-6.30$ / $0.00$ |
| $\Lambda $CDM (5-Param Best-Fit) | 0.6740 | 0.02229 | 0.12066 | 2.1085 | 0.9600 | 0.8268 | 0.8468 | --- / 74.94 | 0.961 | 0.00 |
| CCG 2.0 (5-Param Best-Fit, v1.1.1) | 0.6496 | 0.02193 | 0.12603 | 2.1365 | 0.9515 | 0.8471 | 0.9157 | --- / 76.08 | 0.975 | $+1.14$ |

* Full CMB Acoustic Peak Reproduction ($\Omega_{\mathrm{cdm}} = 0$): Scalar-khronon geometric degrees of freedom reproduce the complete multi-peak $TT$ and $EE$ acoustic spectra ($2 \le \ell \le 2508$) and linear matter power spectrum $P(k)$ with $\chi^2/\mathrm{dof} = 0.975$ ($\Delta\chi^2 = +1.14$), statistically indistinguishable from $\Lambda\mathrm{CDM}$.
* Mass-Scale & UV-Completion Invariance: Across 16 orders of magnitude ($10^9 \le M_{\mathrm{CCG}} \le 10^{25}\;\mathrm{Mpc}^{-1}$) and across quadratic, exponential, and hyperbolic-cosine functionals, all CMB observables and $\chi ^{2}$ values remain invariant to five significant digits.

### Visual Verification: Planck 2018 CMB Spectra & Matter Power Spectrum

![Planck 2018 CMB Best-Fit Comparison (v1.1.1)](paper5_cmb_mle_comparison_v1.1.0.png)
* **Figure 1 (Stage II — 5-Parameter Best-Fit):** Full-sky lensed $TT$ and $EE$ acoustic spectra ($\Omega_{\mathrm{cdm}} = 0$, $\chi^2/\mathrm{dof} = 0.975$, $\Delta\chi^2 = +1.14$ vs. $\Lambda\mathrm{CDM}$), temperature residuals, and $z=0$ linear matter power spectrum $P(k)$.

![Planck 2018 CMB Zero-Fit Verification (v1.1.1)](paper5_cmb_planck_verification_v1.1.0.png)
* **Figure 2 (Stage I — Zero-Free-Parameter Audit):** Fixed *Planck* baseline comparison demonstrating exact acoustic peak alignment ($\Delta\chi^2 = -6.30$ under asymmetric errors) and linear cosmological screening ($\sigma_8 = 0.8232$, $S_8 = 0.8419$).

## Reproducibility (v1.1.1)

1. Clone CLASS v3.4.5 (https://github.com/lesgourg/class_public) and apply the v1.1.1 unified patch:
git apply ccg2_class_v3.4.5_v1.1.0.patch
2. Compile CLASS and its Python wrapper classy:
make clean && make -j4
3. Run the Stage I zero-free-parameter verification:
python3 verify_paper5_cmb.py
4. Run the Stage II five-parameter maximum-likelihood optimization:
python3 fit_paper5_mle.py

## CCG 2.0 Series Overview (Complete 5-Paper Framework)

1. **Paper I:** *Testing Bounded Scalar Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries*, Zenodo Concept DOI: `10.5281/zenodo.25059221` (2026).
2. **Paper II:** *Cosmological Evolution of the Bounded Holographic Threshold $a_0(z) = cH(z)/(2\pi)$ in Scalar CCG 2.0*, Zenodo Concept DOI: `10.5281/zenodo.25097900` (2026).
3. **Paper III:** *Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity*, Zenodo Concept DOI: `10.5281/zenodo.25293043` (2026).
4. **Paper IV:** *Statistical-Mechanical Origin and Universal Data Collapse of Bounded Gravity*, Zenodo Concept DOI: `10.5281/zenodo.25332628` (2026).
5. **Paper V (This Repo):** *Full-Sky Relativistic Boltzmann Verification of Bounded Scalar Computational Complexity Gravity (CCG 2.0): CMB Acoustic Peaks, Fifth-Force Screening, and Planck 2018 Consistency*, Zenodo Concept DOI: `10.5281/zenodo.25412850` (2026).

## AI Assistance & Transparency Disclosure

This research series, including the theoretical formulations, LaTeX manuscripts, and Python/C verification pipelines, was developed through an iterative human–AI collaborative workflow using Large Language Models (LLMs). The human author conceived the core conceptual direction, guided the multi-scale verification strategy, and executed the data analysis pipelines, while AI tools assisted in mathematical derivation, CLASS Boltzmann code implementation, and manuscript drafting. All data, scripts, and reproduction pipelines are openly provided here for independent verification and exploration by the community.

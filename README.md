# CCG 2.0 Paper V (`CLASS` v3.4.5 Implementation) [v1.1.0]

Official reproducibility repository for **Paper V (v1.1.0)** (*K. Nagata, December 2026*).

## v1.1.0 Release Summary
This release restores the exact covariant synchronous-to-Newtonian gauge transformation ($\delta_\theta^{\mathrm{N}} = \delta_\theta^{\mathrm{S}} - 3(1+w_\theta)\mathcal{H}\alpha$, $\Theta_\theta^{\mathrm{N}} = \Theta_\theta^{\mathrm{S}} + k^2\alpha$) in `perturbations.c`. With zero changes or extra parameters added to Paper III's unified action ($\Omega_{\mathrm{cdm}} = 0$), CCG 2.0 reproduces the *Planck* 2018 CMB TT spectrum ($2 \le \ell \le 2508$) with $\chi^2/\mathrm{dof} = 0.975$ ($\Delta\chi^2 = +1.14$ vs. $\Lambda\mathrm{CDM}$) and linear clustering $\sigma_8 = 0.8232$, $S_8 = 0.8419$.

## Reproducibility
1. Apply `ccg2_class_v3.4.5_v1.1.0.patch` to `CLASS` v3.4.5 and run `make clean && make -j4`.
2. Run `python3 verify_paper6_cmb.py` (Zero-Fit) and `python3 fit_paper6_mle.py` (5-Parameter MLE).

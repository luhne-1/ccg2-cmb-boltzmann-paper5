import os
import time
import urllib.request
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from classy import Class

PLANCK_FILE = "COM_PowerSpect_CMB-TT-binned_R3.01.txt"

def load_planck_tt():
    data = np.loadtxt(PLANCK_FILE, comments="#")
    return data[:, 0], data[:, 1], data[:, 2], data[:, 3], 0.5 * (data[:, 2] + data[:, 3]), data[:, 4]

BASE_CFG = {
    'tau_reio': 0.0544,
    'output': 'tCl,pCl,lCl,mPk',
    'lensing': 'yes',
    'l_max_scalars': 2508,
    'P_k_max_h/Mpc': 2.0,
    'gauge': 'newtonian',
    'evolver': 0,
    'a_ini_over_a_today_default': 1e-16
}

def eval_chi2(params, is_ccg, ell_obs, dl_obs, err_sym):
    h, omega_b, omega_dm, ln10As, n_s = params
    if not (0.55 < h < 0.85 and 0.018 < omega_b < 0.027 and 0.05 < omega_dm < 0.25 and 2.5 < ln10As < 3.6 and 0.88 < n_s < 1.05):
        return 1e12
    cfg = BASE_CFG.copy()
    cfg['h'] = h
    cfg['omega_b'] = omega_b
    cfg['A_s'] = np.exp(ln10As) * 1e-10
    cfg['n_s'] = n_s
    if is_ccg:
        cfg['omega_cdm'] = 0.0
        cfg['Omega0_ccg'] = omega_dm / (h ** 2)
        cfg['M_ccg'] = 1.0e10
    else:
        cfg['omega_cdm'] = omega_dm

    cosmo = Class()
    try:
        cosmo.set(cfg)
        cosmo.compute()
        cls = cosmo.lensed_cl(2508)
        T_cmb = cosmo.T_cmb() * 1e6
        ell_th = cls['ell'][2:]
        factor = ell_th * (ell_th + 1.0) / (2.0 * np.pi) * (T_cmb ** 2)
        dl_th = factor * cls['tt'][2:]
        dl_i = np.interp(ell_obs, ell_th, dl_th)
        chi2 = np.sum(((dl_obs - dl_i) / err_sym) ** 2)
        cosmo.struct_cleanup()
        cosmo.empty()
        return float(chi2)
    except Exception:
        try:
            cosmo.struct_cleanup()
            cosmo.empty()
        except Exception:
            pass
        return 1e12

def get_full_spectra(params, is_ccg):
    h, omega_b, omega_dm, ln10As, n_s = params
    cfg = BASE_CFG.copy()
    cfg['h'] = h
    cfg['omega_b'] = omega_b
    cfg['A_s'] = np.exp(ln10As) * 1e-10
    cfg['n_s'] = n_s
    if is_ccg:
        cfg['omega_cdm'] = 0.0
        cfg['Omega0_ccg'] = omega_dm / (h ** 2)
        cfg['M_ccg'] = 1.0e10
    else:
        cfg['omega_cdm'] = omega_dm

    cosmo = Class()
    cosmo.set(cfg)
    cosmo.compute()
    cls = cosmo.lensed_cl(2508)
    T_cmb = cosmo.T_cmb() * 1e6
    sig8 = cosmo.sigma8()
    Omega_m = (omega_b + omega_dm) / (h ** 2)
    S8 = sig8 * np.sqrt(Omega_m / 0.3)

    ell_th = cls['ell'][2:]
    factor = ell_th * (ell_th + 1.0) / (2.0 * np.pi) * (T_cmb ** 2)
    dl_tt = factor * cls['tt'][2:]
    dl_ee = factor * cls['ee'][2:]

    k_grid = np.logspace(-3, 0.3, 150)
    pk = np.array([cosmo.pk(k * h, 0.0) * (h ** 3) for k in k_grid])
    cosmo.struct_cleanup()
    cosmo.empty()
    return ell_th, dl_tt, dl_ee, k_grid, pk, sig8, S8

def main():
    t0 = time.time()
    ell_obs, dl_obs, err_low, err_high, err_sym, _ = load_planck_tt()
    x0 = np.array([0.6736, 0.02237, 0.1200, np.log(21.00), 0.9649])

    print("1/2 Optimizing Standard Lambda-CDM (5 standard parameters)...")
    res_lcdm = minimize(eval_chi2, x0, args=(False, ell_obs, dl_obs, err_sym),
                        method='Nelder-Mead', options={'maxiter': 80, 'xatol': 1e-3, 'fatol': 0.5})
    p_lcdm_bf = res_lcdm.x
    chi2_lcdm_bf = res_lcdm.fun
    print(f"    Done. Lambda-CDM Min Chi^2 = {chi2_lcdm_bf:.2f}")

    print("2/2 Optimizing CCG 2.0 Unified Action (same 5 parameters, zero extra params)...")
    # Start near higher A_s to compensate initial phase-transition damping
    x0_ccg = np.array([0.6736, 0.02237, 0.1200, np.log(26.00), 0.9649])
    res_ccg = minimize(eval_chi2, x0_ccg, args=(True, ell_obs, dl_obs, err_sym),
                       method='Nelder-Mead', options={'maxiter': 100, 'xatol': 1e-3, 'fatol': 0.5})
    p_ccg_bf = res_ccg.x
    chi2_ccg_bf = res_ccg.fun
    print(f"    Done in {time.time()-t0:.1f}s. CCG 2.0 Min Chi^2 = {chi2_ccg_bf:.2f}")

    ell_th, tt_l, ee_l, k_g, pk_l, sig8_l, S8_l = get_full_spectra(p_lcdm_bf, False)
    _,      tt_c, ee_c, _,   pk_c, sig8_c, S8_c = get_full_spectra(p_ccg_bf, True)

    dchi2 = chi2_ccg_bf - chi2_lcdm_bf
    dof = len(ell_obs) - 5

    print("\n" + "=" * 74)
    print("MAXIMUM LIKELIHOOD PARAMETER ESTIMATION: PLANCK 2018 TT (N=83, dof=78)")
    print("=" * 74)
    print(f"{'Parameter':<22} | {'Lambda-CDM BestFit':<22} | {'CCG 2.0 BestFit':<22}")
    print("-" * 74)
    print(f"{'h (H0 / 100)':<22} | {p_lcdm_bf[0]:<22.4f} | {p_ccg_bf[0]:<22.4f}")
    print(f"{'omega_b':<22} | {p_lcdm_bf[1]:<22.5f} | {p_ccg_bf[1]:<22.5f}")
    print(f"{'omega_dm (cdm / ccg)':<22} | {p_lcdm_bf[2]:<22.5f} | {p_ccg_bf[2]:<22.5f}")
    print(f"{'10^9 A_s':<22} | {np.exp(p_lcdm_bf[3])*0.1:<22.4f} | {np.exp(p_ccg_bf[3])*0.1:<22.4f}")
    print(f"{'n_s':<22} | {p_lcdm_bf[4]:<22.4f} | {p_ccg_bf[4]:<22.4f}")
    print("-" * 74)
    print(f"{'sigma_8 (z=0)':<22} | {sig8_l:<22.4f} | {sig8_c:<22.4f}")
    print(f"{'S_8 = sigma8*(Om/0.3)^0.5':<22} | {S8_l:<22.4f} | {S8_c:<22.4f}")
    print(f"{'Min Chi^2 (TT)':<22} | {chi2_lcdm_bf:<22.2f} | {chi2_ccg_bf:<22.2f}")
    print(f"{'Chi^2 / dof':<22} | {chi2_lcdm_bf/dof:<22.3f} | {chi2_ccg_bf/dof:<22.3f}")
    print(f"{'Delta Chi^2':<22} | {'0.00 (Reference)':<22} | {dchi2:<+22.2f}")
    print("=" * 74 + "\n")

    fig = plt.figure(figsize=(15, 8.5), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1], hspace=0.28, wspace=0.22)

    ax_tt = fig.add_subplot(gs[0, 0])
    ax_tt.errorbar(ell_obs, dl_obs, yerr=[err_low, err_high], fmt='o', color='black',
                   markersize=2.8, elinewidth=0.8, alpha=0.75, label='Planck 2018 Binned TT')
    ax_tt.plot(ell_th, tt_l, '--', color='gray', linewidth=1.4,
               label=rf'$\Lambda$CDM Best-Fit ($\chi^2 = {chi2_lcdm_bf:.1f}$)')
    ax_tt.plot(ell_th, tt_c, '-', color='#d62728', linewidth=1.5,
               label=rf'CCG 2.0 Best-Fit ($\chi^2 = {chi2_ccg_bf:.1f}, \Delta\chi^2 = {dchi2:+.1f}$)')
    ax_tt.set_xscale('log')
    ax_tt.set_xlim(2, 2500)
    ax_tt.set_ylabel(r'$\mathcal{D}_\ell^{TT}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_tt.set_title('Planck 2018 CMB TT Spectrum (5-Parameter Best-Fit)', fontsize=11.5, fontweight='bold')
    ax_tt.legend(loc='upper left', frameon=True, fontsize=8.5)
    ax_tt.grid(True, which='both', linestyle=':', alpha=0.4)

    ax_ee = fig.add_subplot(gs[0, 1])
    ax_ee.plot(ell_th, ee_l, '--', color='gray', linewidth=1.5, label=r'$\Lambda$CDM Best-Fit EE')
    ax_ee.plot(ell_th, ee_c, '-', color='#2ca02c', linewidth=1.5, label='CCG 2.0 Best-Fit EE')
    ax_ee.set_xscale('log')
    ax_ee.set_xlim(2, 2500)
    ax_ee.set_ylabel(r'$\mathcal{D}_\ell^{EE}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_ee.set_title('Predicted CMB E-Mode Polarization (EE)', fontsize=11.5, fontweight='bold')
    ax_ee.legend(loc='upper left', frameon=True, fontsize=8.5)
    ax_ee.grid(True, which='both', linestyle=':', alpha=0.4)

    tt_l_i = np.interp(ell_obs, ell_th, tt_l)
    ax_res = fig.add_subplot(gs[1, 0])
    ax_res.axhline(0, color='gray', linestyle='--', linewidth=1.0)
    ax_res.errorbar(ell_obs, dl_obs - tt_l_i, yerr=[err_low, err_high], fmt='o',
                    color='black', markersize=2.5, elinewidth=0.7, alpha=0.6)
    ax_res.plot(ell_th, tt_c - tt_l, '-', color='#d62728', linewidth=1.4)
    ax_res.set_xscale('log')
    ax_res.set_xlim(2, 2500)
    ax_res.set_ylim(-150, 150)
    ax_res.set_xlabel(r'Multipole $\ell$', fontsize=10.5)
    ax_res.set_ylabel(r'$\Delta \mathcal{D}_\ell^{TT}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_res.set_title('TT Residuals vs. Planck 2018 Error Bars', fontsize=11, fontweight='bold')
    ax_res.grid(True, which='both', linestyle=':', alpha=0.4)

    ax_pk = fig.add_subplot(gs[1, 1])
    ax_pk.loglog(k_g, pk_l, '--', color='gray', linewidth=1.5,
                 label=rf'$\Lambda$CDM ($S_8 = {S8_l:.3f}$)')
    ax_pk.loglog(k_g, pk_c, '-', color='#1f77b4', linewidth=1.7,
                 label=rf'CCG 2.0 ($S_8 = {S8_c:.3f}$)')
    ax_pk.set_xlabel(r'Wavenumber $k\ [h\,\mathrm{Mpc}^{-1}]$', fontsize=10.5)
    ax_pk.set_ylabel(r'$P(k)\ [(h^{-1}\mathrm{Mpc})^3]$', fontsize=10.5)
    ax_pk.set_title(r'Predicted Linear Matter Power Spectrum $P(k)$ at $z=0$', fontsize=11, fontweight='bold')
    ax_pk.legend(loc='lower left', frameon=True, fontsize=8.5)
    ax_pk.grid(True, which='both', linestyle=':', alpha=0.4)

    plt.savefig('paper5_cmb_mle_comparison.png', bbox_inches='tight')
    print("Saved MLE figure: paper5_cmb_mle_comparison.png")

if __name__ == '__main__':
    main()

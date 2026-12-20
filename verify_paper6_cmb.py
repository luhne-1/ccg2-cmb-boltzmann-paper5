import os
import urllib.request
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from classy import Class

PLANCK_HOST = "pla.esac.esa.int"
PLANCK_PATH = "pla-sl/data-action?COSMOLOGY.FILE_ID=COM_PowerSpect_CMB-TT-binned_R3.01.txt"
PLANCK_FILE = "COM_PowerSpect_CMB-TT-binned_R3.01.txt"

def load_planck_tt():
    if not os.path.exists(PLANCK_FILE):
        url = "https://" + PLANCK_HOST + "/" + PLANCK_PATH
        urllib.request.urlretrieve(url, PLANCK_FILE)
    data = np.loadtxt(PLANCK_FILE, comments="#")
    return data[:, 0], data[:, 1], data[:, 2], data[:, 3], 0.5 * (data[:, 2] + data[:, 3]), data[:, 4]

COMMON_PARAMS = {
    'h': 0.6736,
    'omega_b': 0.02237,
    'A_s': 2.100e-9,
    'n_s': 0.9649,
    'tau_reio': 0.0544,
    'output': 'tCl,pCl,lCl,mPk',
    'lensing': 'yes',
    'l_max_scalars': 2508,
    'P_k_max_h/Mpc': 10.0,
    'gauge': 'newtonian', 'evolver': 0, 'radiation_streaming_approximation': 3,
    'a_ini_over_a_today_default': 1e-16
}

def main():
    ell_obs, dl_obs, err_low, err_high, err_sym, dl_planck_bf = load_planck_tt()

    print("1/2 Computing Standard Lambda-CDM...")
    lcdm = Class()
    p_lcdm = COMMON_PARAMS.copy()
    p_lcdm['omega_cdm'] = 0.1200
    lcdm.set(p_lcdm)
    lcdm.compute()
    cls_lcdm = lcdm.lensed_cl(2508)
    T_cmb = lcdm.T_cmb() * 1e6
    sig8_lcdm = lcdm.sigma8()

    print("2/2 Computing CCG 2.0 Unified Action (Omega_cdm = 0)...")
    ccg = Class()
    p_ccg = COMMON_PARAMS.copy()
    p_ccg['omega_cdm']  = 0.0
    p_ccg['Omega0_ccg'] = 0.1200 / (COMMON_PARAMS['h'] ** 2)
    p_ccg['M_ccg']      = 1.0e25
    ccg.set(p_ccg)
    ccg.compute()
    cls_ccg = ccg.lensed_cl(2508)
    sig8_ccg = ccg.sigma8()

    ell_th = cls_lcdm['ell'][2:]
    factor = ell_th * (ell_th + 1.0) / (2.0 * np.pi) * (T_cmb ** 2)
    dl_lcdm = factor * cls_lcdm['tt'][2:]
    dl_ccg  = factor * cls_ccg['tt'][2:]

    dl_lcdm_i = np.interp(ell_obs, ell_th, dl_lcdm)
    dl_ccg_i  = np.interp(ell_obs, ell_th, dl_ccg)

    chi2_bf   = np.sum(((dl_obs - dl_planck_bf) / err_sym) ** 2)
    chi2_lcdm = np.sum(((dl_obs - dl_lcdm_i) / err_sym) ** 2)
    chi2_ccg  = np.sum(((dl_obs - dl_ccg_i) / err_sym) ** 2)
    dchi2     = chi2_ccg - chi2_lcdm
    dof       = len(ell_obs)

    Omega_m = (COMMON_PARAMS['omega_b'] + 0.1200) / (COMMON_PARAMS['h'] ** 2)
    S8_lcdm = sig8_lcdm * np.sqrt(Omega_m / 0.3)
    S8_ccg  = sig8_ccg  * np.sqrt(Omega_m / 0.3)

    print("\n" + "=" * 66)
    print("RIGOROUS BOLTZMANN AUDIT: PLANCK 2018 & STRUCTURE GROWTH")
    print("=" * 66)
    print(f"Binned Data Points (TT)   : N = {dof}")
    print(f"Planck Official BestFit   : Chi^2 = {chi2_bf:.2f}")
    print(f"CLASS Lambda-CDM Baseline : Chi^2 = {chi2_lcdm:.2f} (sigma8 = {sig8_lcdm:.4f}, S8 = {S8_lcdm:.4f})")
    print(f"CCG 2.0 Unified Action    : Chi^2 = {chi2_ccg:.2f} (sigma8 = {sig8_ccg:.4f}, S8 = {S8_ccg:.4f})")
    print(f"Delta Chi^2 (CCG - LCDM)  : {dchi2:+.2f}")
    print("=" * 66 + "\n")

    k_grid = np.logspace(-3, 0.8, 200)
    h = COMMON_PARAMS['h']
    pk_lcdm = np.array([lcdm.pk(k * h, 0.0) * (h ** 3) for k in k_grid])
    pk_ccg  = np.array([ccg.pk(k * h, 0.0) * (h ** 3) for k in k_grid])

    fig = plt.figure(figsize=(15, 8.5), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1], hspace=0.28, wspace=0.22)

    ax_tt = fig.add_subplot(gs[0, 0])
    ax_tt.errorbar(ell_obs, dl_obs, yerr=[err_low, err_high], fmt='o', color='black',
                   markersize=2.8, elinewidth=0.8, alpha=0.75, label='Planck 2018 Binned TT')
    ax_tt.plot(ell_th, dl_lcdm, '--', color='gray', linewidth=1.4,
               label=rf'$\Lambda$CDM ($\chi^2 = {chi2_lcdm:.1f}$)')
    ax_tt.plot(ell_th, dl_ccg, '-', color='#d62728', linewidth=1.5,
               label=rf'CCG 2.0 ($\chi^2 = {chi2_ccg:.1f}, \Delta\chi^2 = {dchi2:+.1f}$)')
    ax_tt.set_xscale('log')
    ax_tt.set_xlim(2, 2500)
    ax_tt.set_ylabel(r'$\mathcal{D}_\ell^{TT}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_tt.set_title('CMB Temperature Power Spectrum (TT)', fontsize=11.5, fontweight='bold')
    ax_tt.legend(loc='upper left', frameon=True, fontsize=8.5)
    ax_tt.grid(True, which='both', linestyle=':', alpha=0.4)

    ax_ee = fig.add_subplot(gs[0, 1])
    ee_lcdm = factor * cls_lcdm['ee'][2:]
    ee_ccg  = factor * cls_ccg['ee'][2:]
    ax_ee.plot(ell_th, ee_lcdm, '--', color='gray', linewidth=1.5, label=r'$\Lambda$CDM EE Polarization')
    ax_ee.plot(ell_th, ee_ccg, '-', color='#2ca02c', linewidth=1.5, label='CCG 2.0 EE Polarization')
    ax_ee.set_xscale('log')
    ax_ee.set_xlim(2, 2500)
    ax_ee.set_ylabel(r'$\mathcal{D}_\ell^{EE}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_ee.set_title('CMB E-Mode Polarization Spectrum (EE)', fontsize=11.5, fontweight='bold')
    ax_ee.legend(loc='upper left', frameon=True, fontsize=8.5)
    ax_ee.grid(True, which='both', linestyle=':', alpha=0.4)

    ax_res = fig.add_subplot(gs[1, 0])
    ax_res.axhline(0, color='gray', linestyle='--', linewidth=1.0)
    ax_res.errorbar(ell_obs, dl_obs - dl_lcdm_i, yerr=[err_low, err_high], fmt='o',
                    color='black', markersize=2.5, elinewidth=0.7, alpha=0.6)
    ax_res.plot(ell_th, dl_ccg - dl_lcdm, '-', color='#d62728', linewidth=1.4)
    ax_res.set_xscale('log')
    ax_res.set_xlim(2, 2500)
    ax_res.set_ylim(-180, 180)
    ax_res.set_xlabel(r'Multipole $\ell$', fontsize=10.5)
    ax_res.set_ylabel(r'$\Delta \mathcal{D}_\ell^{TT}\ [\mu\mathrm{K}^2]$', fontsize=10.5)
    ax_res.set_title('TT Residuals vs. Planck 2018 Error Bars', fontsize=11, fontweight='bold')
    ax_res.grid(True, which='both', linestyle=':', alpha=0.4)

    ax_pk = fig.add_subplot(gs[1, 1])
    ax_pk.loglog(k_grid, pk_lcdm, '--', color='gray', linewidth=1.5,
                 label=rf'$\Lambda$CDM ($S_8 = {S8_lcdm:.3f}$)')
    ax_pk.loglog(k_grid, pk_ccg, '-', color='#1f77b4', linewidth=1.7,
                 label=rf'CCG 2.0 ($S_8 = {S8_ccg:.3f}$)')
    ax_pk.set_xlabel(r'Wavenumber $k\ [h\,\mathrm{Mpc}^{-1}]$', fontsize=10.5)
    ax_pk.set_ylabel(r'$P(k)\ [(h^{-1}\mathrm{Mpc})^3]$', fontsize=10.5)
    ax_pk.set_title(r'Linear Matter Power Spectrum $P(k)$ at $z=0$', fontsize=11, fontweight='bold')
    ax_pk.legend(loc='lower left', frameon=True, fontsize=8.5)
    ax_pk.grid(True, which='both', linestyle=':', alpha=0.4)

    plt.savefig('paper6_cmb_planck_verification.png', bbox_inches='tight')
    print("Saved 4-panel publication figure: paper6_cmb_planck_verification.png")

    lcdm.struct_cleanup(); lcdm.empty()
    ccg.struct_cleanup(); ccg.empty()

if __name__ == '__main__':
    main()

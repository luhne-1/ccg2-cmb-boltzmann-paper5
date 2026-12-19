import numpy as np
from classy import Class
from verify_paper5_cmb import load_planck_tt, COMMON_PARAMS

def main():
    ell_obs, dl_obs, err_low, err_high, err_sym, dl_planck_bf = load_planck_tt()

    lcdm = Class()
    p_lcdm = COMMON_PARAMS.copy()
    p_lcdm['omega_cdm'] = 0.1200
    lcdm.set(p_lcdm)
    lcdm.compute()
    cls_lcdm = lcdm.lensed_cl(2508)
    T_cmb = lcdm.T_cmb() * 1e6
    ell_th = cls_lcdm['ell'][2:]
    factor = ell_th * (ell_th + 1.0) / (2.0 * np.pi) * (T_cmb ** 2)
    dl_lcdm_i = np.interp(ell_obs, ell_th, factor * cls_lcdm['tt'][2:])
    chi2_lcdm = np.sum(((dl_obs - dl_lcdm_i) / err_sym) ** 2)
    Omega_m = (COMMON_PARAMS['omega_b'] + 0.1200) / (COMMON_PARAMS['h'] ** 2)
    S8_lcdm = lcdm.sigma8() * np.sqrt(Omega_m / 0.3)
    lcdm.struct_cleanup(); lcdm.empty()

    print(f"\nBaseline Lambda-CDM : Chi^2 = {chi2_lcdm:.2f}, S8 = {S8_lcdm:.4f}")
    print("-" * 68)
    print(f"{'M_ccg [Mpc^-1]':<18} | {'Chi^2 (TT)':<12} | {'Delta Chi^2':<12} | {'sigma8':<8} | {'S8':<8}")
    print("-" * 68)

    for m_val in [1e9, 3e9, 1e10, 3e10, 1e11]:
        ccg = Class()
        p_ccg = COMMON_PARAMS.copy()
        p_ccg['omega_cdm']  = 0.0
        p_ccg['Omega0_ccg'] = 0.1200 / (COMMON_PARAMS['h'] ** 2)
        p_ccg['M_ccg']      = m_val
        ccg.set(p_ccg)
        ccg.compute()
        cls_ccg = ccg.lensed_cl(2508)
        dl_ccg_i = np.interp(ell_obs, ell_th, factor * cls_ccg['tt'][2:])
        chi2_ccg = np.sum(((dl_obs - dl_ccg_i) / err_sym) ** 2)
        sig8 = ccg.sigma8()
        s8 = sig8 * np.sqrt(Omega_m / 0.3)
        print(f"{m_val:<18.1e} | {chi2_ccg:<12.2f} | {chi2_ccg - chi2_lcdm:<+12.2f} | {sig8:<8.4f} | {s8:<8.4f}")
        ccg.struct_cleanup(); ccg.empty()
    print("-" * 68)

if __name__ == '__main__':
    main()

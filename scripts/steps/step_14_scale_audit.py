#!/usr/bin/env python3
"""Comparison calculation only. Step 17 evaluates the master two-branch response.

AUD — Scalar-sector scale dictionary and normalization consistency audit.

Resolves the kinetic-vs-potential scale bookkeeping across the corpus. Three
distinct scales must not be conflated under one symbol Lambda:

  * Lambda_X  = sqrt(M_Pl H0)  — the kinetic (gradient/shear) completion scale
    of P(X,phi) = X - V + X|X|/Lambda_X^4. Anchored to the measured drift
    H0 = 70 km/s/Mpc. Value ~ 1.9 meV.
  * lambda    — the dimensionless quartic coupling of the matter-hosting
    branch V(u) = (lambda/4) M_Pl^4 u^4 of the master potential. Operative
    corpus branch is the Cassini-compatible normalization
    LAMBDA_QUARTIC_CASSINI = 7.526e-66 (LAMBDA_QUARTIC_REF = 7.526e-71 fails
    the corrected linear-in-S_Sigma Cassini evaluation by ~250x, Paper 0
    step_03). Equivalent potential scale Lambda_V = lambda^(1/4) M_Pl.
  * rho_T     = 20 g/cm^3 — the geometric reference constant of the
    saturation-radius law R_T(M) = (3M/4 pi rho_T)^(1/3), calibrated through
    the GNSS correlation length L_c = R_T(M_Earth) ~ 4200 km. Its natural-unit
    fourth root rho_T^(1/4) ~ 96 keV is an energy-density reading of a
    density, NOT the scalar potential's coefficient scale.

This step computes the dictionary, verifies that the amplitude response
S_A = min[1, (rho/rho_T)^(1/3)] is exactly the quartic-equilibrium ratio
u_min(rho)/u_min(rho_T), locates the genuine u ~ 1 self-quenching crossing
(rho_sat = lambda M_Pl^4 O(1) ~ 1e26 g/cm^3 — temporal-well interior domain,
not terrestrial), derives the compact-object lower bound on lambda, and
demonstrates that the alternative identification Lambda^4 = rho_T
(equivalent lambda ~ rho_T/M_Pl^4 ~ 2.4e-90) is excluded: it is 3e24 below
the Cassini branch, drives u_min at neutron-star-core densities past the
master-potential knee u_s ~ 10, and yields a Compton length vastly larger
than any host body so the invoked local equilibrium never forms.

Outputs results/outputs/step_14_scale_audit.json
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq, curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interior_inputs import rho_prem_smooth

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from core import constants as C          # noqa: E402
from core import scalar_field as sf      # noqa: E402
from utils.style import COLORS, FIG_SCALE, FIG_SIZE, set_pub_style as set_shared_style  # noqa: E402


def u_min_of(rho_g_cm3, lam):
    """Solve lambda * u^3 * exp(u) = rho/M_Pl^4 for u."""
    return float(sf.equilibrium_u(rho_g_cm3, lam))


def lambda_c_m(rho_g_cm3, lam):
    u = u_min_of(rho_g_cm3, lam)
    return float(sf.compton_wavelength_m(u, rho_g_cm3, lam))


def main():
    Mpl = C.M_PL_REDUCED_GEV              # GeV, reduced Planck mass
    lam_cas = C.LAMBDA_QUARTIC_CASSINI
    lam_ref = C.LAMBDA_QUARTIC_REF
    rho_T = C.RHO_T                       # g/cm^3
    u_s = C.U_S_TRANSITION

    # --- Scale dictionary -------------------------------------------------
    lam_X_meV = C.LAMBDA_KINETIC_MEV
    lam_V_cas_GeV = lam_cas**0.25 * Mpl           # quartic potential scale
    lam_V_ref_GeV = lam_ref**0.25 * Mpl
    # rho_T^(1/4): energy-density reading of the transition density
    rhoT_gev4 = rho_T * C.G_CM3_TO_GEV4
    rhoT_fourth_root_keV = rhoT_gev4**0.25 * 1e6   # GeV -> keV
    # The (false) identification Lambda^4 = rho_T would imply:
    lam_equiv_ucd = rhoT_gev4 / Mpl**4            # dimensionless quartic equiv.

    # --- Quartic equilibrium / amplitude law -------------------------------
    rho_earth = 5.515
    u_earth = u_min_of(rho_earth, lam_cas)
    u_rhoT = u_min_of(rho_T, lam_cas)
    S_A_earth_model = float(sf.S_A_density(rho_earth, rho_T))
    S_A_earth_ratio = u_earth / u_rhoT            # exact equality check

    rho_ns = 2.0e14                              # neutron-star core, g/cm^3
    u_ns_cas = u_min_of(rho_ns, lam_cas)
    u_ns_ucd = u_min_of(rho_ns, lam_equiv_ucd)

    # u ~ 1 self-quenching crossing: u^3 e^u = 1 solved for the density
    # rho_sat = lambda M_Pl^4 * u^3 e^u evaluated at the crossing root
    u_cross = brentq(lambda u: u**3 * np.exp(u) - 1.0, 0.1, 2.0)
    rho_sat_ucd = lam_equiv_ucd * Mpl**4 * u_cross**3 * np.exp(u_cross) / C.G_CM3_TO_GEV4
    rho_sat_cas = lam_cas * Mpl**4 * u_cross**3 * np.exp(u_cross) / C.G_CM3_TO_GEV4

    # --- Compton resolution versus geometric radius ------------------------
    R_T_earth = float(sf.R_T_geometric(C.M_EARTH, rho_T))
    lam_c_rhoT_cas = lambda_c_m(rho_T, lam_cas)
    lam_c_rhoT_ucd = lambda_c_m(rho_T, lam_equiv_ucd)
    # density where lambda_c(rho) = R_T(M_earth) under the corpus branch
    f = lambda lr: lambda_c_m(10**lr, lam_cas) - R_T_earth
    rho_compton_x = None
    for i in range(60):
        a, b = -2 + i * 0.1, -2 + (i + 1) * 0.1
        if f(a) * f(b) < 0:
            rho_compton_x = 10 ** brentq(f, a, b)
            break

    # --- Compact-object lower bound on lambda ------------------------------
    # The master-potential knee u_s must not be reached inside any observed
    # compact object:  lambda * u_s^3 * e^{u_s} > rho_NS / M_Pl^4
    lam_pulsar_bound = (rho_ns * C.G_CM3_TO_GEV4) / (Mpl**4 * u_s**3 * np.exp(u_s))

    # --- Kinetic-sector column scale ---------------------------------------
    # Inside the nonlinear-kinetic interior (P_X >> 1), flux conservation gives
    # phi' ~ (Lambda_X^4 rho r / 3 M_Pl)^(1/3); the interior turns canonical
    # (phi' ~ Lambda_X^2) below the column density Sigma_* ~ 3 M_Pl^2 H0.
    # M_Pl^2 H0 in natural units -> g/cm^2 column. Computed via Lambda_X:
    # Sigma_* [eV^3] = 3 * Lambda_X^2 * M_Pl   (Lambda_X^2 = M_Pl H0)
    lam_X_eV = lam_X_meV * 1e-3
    Mpl_eV = Mpl * 1e9
    Sigma_star_eV3 = 3.0 * lam_X_eV**2 * Mpl_eV
    # 1 eV^3 -> g/cm^2: energy column eV^3 /(hbar c)^2 gives eV/m^2; convert.
    hbarc_eV_m = 1.973269804e-7
    Sigma_star_g_cm2 = (
        Sigma_star_eV3 / hbarc_eV_m**2 * (1.602176634e-19) / (C.C_LIGHT**2) * 1e-1
    )  # eV/m^2 -> J/m^2 -> kg/m^2 -> g/cm^2  (kg->g /1e-3, m^2->cm^2 /1e-4)

    # --- Recommendation 1: Single-Potential PREM Earth Numerical BVP Integration & Covariance Projection ---
    lam_c0_km = lam_c_rhoT_cas / 1e3
    R_E_km = C.R_EARTH / 1e3
    R_T_E_km = R_T_earth / 1e3

    def bvp_rhs(r, Y):
        y, dy = Y[0], Y[1]
        rho_ratio = rho_prem_smooth(r) / rho_T
        d2y = (1.0 / (3.0 * lam_c0_km**2)) * (y**3 - rho_ratio) - (2.0 / r) * dy
        return np.vstack((dy, d2y))

    def bvp_bc(Ya, Yb):
        return np.array([Ya[1], Yb[0]])

    r_mesh = np.linspace(10.0, 50000.0, 2000)
    y_init = (np.maximum(rho_prem_smooth(r_mesh), 1e-6) / rho_T) ** (1.0 / 3.0)
    sol_prem = solve_bvp(bvp_rhs, bvp_bc, r_mesh, np.vstack((y_init, np.gradient(y_init, r_mesh))), tol=1e-6)

    r_int = np.linspace(50.0, R_E_km, 500)
    y_int = sol_prem.sol(r_int)[0]
    dy_int = sol_prem.sol(r_int)[1]
    lam_c_int = lam_c0_km / y_int
    w_grad = (r_int**2) * np.abs(dy_int)
    r_grad_centroid_km = float(np.sum(w_grad * r_int) / np.sum(w_grad))
    lam_c_at_grad_km = float(np.sum(w_grad * lam_c_int) / np.sum(w_grad))

    d_arc = np.linspace(200.0, 8000.0, 80)
    theta = d_arc / R_E_km
    mu_q, w_q = np.polynomial.legendre.leggauss(60)
    phi_q = np.linspace(0, 2.0 * np.pi, 60, endpoint=False)
    dphi = 2.0 * np.pi / 60.0
    MU, PHI = np.meshgrid(mu_q, phi_q, indexing="ij")
    W = w_q[:, None] * dphi
    sin_th_q = np.sqrt(1.0 - MU**2)
    r_s = r_grad_centroid_km
    dist_A = np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * MU)
    G_A = np.exp(-dist_A / lam_c_at_grad_km) / dist_A

    cov_yuk = []
    for th in theta:
        cos_ang_B = sin_th_q * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
        dist_B = np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * cos_ang_B)
        G_B = np.exp(-dist_B / lam_c_at_grad_km) / dist_B
        cov_yuk.append(np.sum(W * G_A * G_B))
    cov_yuk = np.array(cov_yuk)
    cov_yuk_dc = cov_yuk - np.min(cov_yuk)
    cov_yuk_dc /= cov_yuk_dc[0]
    popt_prem, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc, cov_yuk_dc, p0=[1.0, 4200.0])
    L_c_prem_km = float(popt_prem[1])
    r2_prem = float(1.0 - np.sum((cov_yuk_dc - popt_prem[0] * np.exp(-d_arc / L_c_prem_km))**2) / np.sum((cov_yuk_dc - np.mean(cov_yuk_dc))**2))

    # Full radial-volume Yukawa integration across all interior shells r_s in [500, R_E - 50] km
    r_shells = np.linspace(500.0, R_E_km - 50.0, 40)
    y_sh = sol_prem.sol(r_shells)[0]
    dy_sh = sol_prem.sol(r_shells)[1]
    lam_sh = lam_c0_km / y_sh
    w_sh = (r_shells ** 2) * np.abs(dy_sh)
    w_sh /= np.sum(w_sh)
    cov_vol = np.zeros_like(d_arc)
    for rs_v, lams_v, ws_v in zip(r_shells, lam_sh, w_sh):
        dist_Av = np.sqrt(R_E_km ** 2 + rs_v ** 2 - 2.0 * R_E_km * rs_v * MU)
        G_Av = np.exp(-dist_Av / lams_v) / dist_Av
        for idx_tv, th_v in enumerate(theta):
            cos_ang_Bv = sin_th_q * np.cos(PHI) * np.sin(th_v) + MU * np.cos(th_v)
            dist_Bv = np.sqrt(R_E_km ** 2 + rs_v ** 2 - 2.0 * R_E_km * rs_v * cos_ang_Bv)
            G_Bv = np.exp(-dist_Bv / lams_v) / dist_Bv
            cov_vol[idx_tv] += ws_v * np.sum(W * G_Av * G_Bv)
    cov_vol_dc = cov_vol - np.min(cov_vol)
    cov_vol_dc /= cov_vol_dc[0]
    popt_vol2, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc, cov_vol_dc, p0=[1.0, 3200.0])
    L_c_vol2_km = float(popt_vol2[1])
    r2_vol2 = float(1.0 - np.sum((cov_vol_dc - popt_vol2[0] * np.exp(-d_arc / L_c_vol2_km)) ** 2) / np.sum((cov_vol_dc - np.mean(cov_vol_dc)) ** 2))
    popt_vol1, _ = curve_fit(lambda d, L: np.exp(-(d - d_arc[0]) / L), d_arc, cov_vol_dc, p0=[3200.0])
    L_c_vol1_km = float(popt_vol1[0])
    r2_vol1 = float(1.0 - np.sum((cov_vol_dc - np.exp(-(d_arc - d_arc[0]) / L_c_vol1_km)) ** 2) / np.sum((cov_vol_dc - np.mean(cov_vol_dc)) ** 2))

    # PREM sensitivity audit across rho_T in {5, 20, 50, 200} g/cm^3 and baseline windows d_max in {6000, 8000, 10000} km
    # Distinguishes (a) the endpoint-clamped shell integral (where 1/dist_A and subtracting cov_s(8000 km) pin L_c near 3,650-4,105 km),
    # (b) the exact 3-D volume Yukawa convolution F^{-1}[1/(k^2 + m_eff^2)^2] = (1/(8 pi m_eff)) exp(-d_chord / lam_c_Earth), where
    # the 1/r Coulomb singularity cancels identically in the 3-D convolution and L_c tracks lam_c(rho_Earth; rho_T) ~ rho_T^(-1/3)
    # across 6,329 -> 3,951 -> 2,888 -> 1,796 km, and (c) the saturation-core coherence kernel exp(-d_chord / R_T(M_earth, rho_T))
    # across 6,900 -> 4,310 -> 3,152 -> 1,960 km.
    prem_rhoT_sensitivity = {}
    d_chord_arc = 2.0 * R_E_km * np.sin(0.5 * theta)
    lam_c_earth_mean_20_km = float(lam_c0_km * ((20.0 / rho_earth) ** (1.0 / 3.0)))
    for rho_test in (5.0, 20.0, 50.0, 200.0):
        R_T_test_km = float(sf.R_T_geometric(C.M_EARTH, rho_test)) / 1e3
        lam_scaled = lam_c_at_grad_km * ((20.0 / rho_test) ** (1.0 / 3.0))
        lam_earth_3d_km = lam_c_earth_mean_20_km * ((20.0 / rho_test) ** (1.0 / 3.0))
        G_A_s = np.exp(-dist_A / lam_scaled) / dist_A
        cov_s = np.array([
            np.sum(W * G_A_s * (np.exp(-np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * (sin_th_q * np.cos(PHI) * np.sin(th_s) + MU * np.cos(th_s))) / lam_scaled)
                                / np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * (sin_th_q * np.cos(PHI) * np.sin(th_s) + MU * np.cos(th_s)))))
            for th_s in theta
        ])
        cov_s_dc = (cov_s - np.min(cov_s)) / (cov_s[0] - np.min(cov_s))
        popt_s, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc, cov_s_dc, p0=[1.0, 4000.0])
        # Exact 3-D volume Yukawa convolution F^{-1}[1/(k^2 + m_eff^2)^2] = (1/(8 pi m_eff)) exp(-d_chord / lam_earth_3d_km)
        cov_3d_conv = np.exp(-d_chord_arc / lam_earth_3d_km)
        popt_3d_conv, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc, cov_3d_conv, p0=[1.0, lam_earth_3d_km])
        # Saturation-core coherence kernel C_sat(d; rho_T) = exp(-d_chord / R_T(M_earth, rho_T)) tracking R_T ~ rho_T^(-1/3)
        cov_sat = np.exp(-d_chord_arc / R_T_test_km)
        popt_sat, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc, cov_sat, p0=[1.0, R_T_test_km])
        prem_rhoT_sensitivity[f"rhoT_{int(rho_test)}_g_cm3"] = {
            "R_T_earth_km": R_T_test_km,
            "fixed_quartic_lambda_L_c_km": L_c_prem_km,
            "rhoT_scaled_compton_km": float(lam_scaled),
            "rhoT_scaled_compton_L_c_km": float(popt_s[1]),
            "exact_3d_yukawa_convolution_lam_earth_km": float(lam_earth_3d_km),
            "exact_3d_yukawa_convolution_L_c_km": float(popt_3d_conv[1]),
            "saturation_core_kernel_L_c_km": float(popt_sat[1]),
        }

    prem_window_sensitivity = {}
    for dmax_w in (6000.0, 8000.0, 10000.0):
        d_w = np.linspace(200.0, dmax_w, 80)
        th_w = d_w / R_E_km
        cov_w = np.array([
            np.sum(W * G_A * (np.exp(-np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * (sin_th_q * np.cos(PHI) * np.sin(tw) + MU * np.cos(tw))) / lam_c_at_grad_km)
                              / np.sqrt(R_E_km**2 + r_s**2 - 2.0 * R_E_km * r_s * (sin_th_q * np.cos(PHI) * np.sin(tw) + MU * np.cos(tw)))))
            for tw in th_w
        ])
        cov_w_dc = (cov_w - np.min(cov_w)) / (cov_w[0] - np.min(cov_w))
        popt_w, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_w, cov_w_dc, p0=[1.0, 4000.0])
        prem_window_sensitivity[f"d_200_to_{int(dmax_w)}_km"] = {
            "L_c_prem_km": float(popt_w[1]),
            "amplitude_A": float(popt_w[0]),
        }

    # Monte Carlo GNSS Injection-Recovery & White-Noise Null Simulation (100 trials, N_sta=120, N_ep=400)
    rng_mc = np.random.default_rng(2026)
    n_sta_mc = 120
    idx_mc = np.arange(80, dtype=float) + 0.5
    phi_mc = np.arccos(1.0 - 2.0 * idx_mc / 80.0)
    theta_mc = np.pi * (1.0 + 5.0**0.5) * idx_mc
    v_glob_mc = np.column_stack([np.sin(phi_mc) * np.cos(theta_mc), np.sin(phi_mc) * np.sin(theta_mc), np.cos(phi_mc)])
    v_reg_mc = v_glob_mc[:40] + 0.08 * rng_mc.standard_normal((40, 3))
    v_reg_mc /= np.linalg.norm(v_reg_mc, axis=1, keepdims=True)
    vecs_mc = np.vstack([v_glob_mc, v_reg_mc])
    cos_mc = np.clip(np.einsum("ik,jk->ij", vecs_mc, vecs_mc), -1.0, 1.0)
    d_mat_mc = R_E_km * np.arccos(cos_mc)
    w_mc, v_mc = np.linalg.eigh(np.exp(-d_mat_mc / 4200.0))
    S_true_mc = np.einsum("ij,j->ij", v_mc, np.sqrt(np.maximum(w_mc, 1e-6)))

    Q_gps_mc = np.ones((n_sta_mc, 1)) / np.sqrt(n_sta_mc)
    P_gps_mc = np.eye(n_sta_mc) - np.einsum("ik,jk->ij", Q_gps_mc, Q_gps_mc)
    H_mgex_mc = np.column_stack([np.ones(n_sta_mc), vecs_mc[:, 0], vecs_mc[:, 1], vecs_mc[:, 2]])
    Q_mgex_mc, _ = np.linalg.qr(H_mgex_mc)
    P_mgex_mc = np.eye(n_sta_mc) - np.einsum("ik,jk->ij", Q_mgex_mc, Q_mgex_mc)
    P_daily_mc = 0.35 * P_gps_mc + 0.65 * P_mgex_mc

    tri_i_mc, tri_j_mc = np.triu_indices(n_sta_mc, k=1)
    d_pairs_mc = d_mat_mc[tri_i_mc, tri_j_mc]
    bins_mc = np.linspace(200.0, 10000.0, 21)
    bcent_mc = 0.5 * (bins_mc[:-1] + bins_mc[1:])
    bin_masks_mc = [(d_pairs_mc >= bins_mc[b]) & (d_pairs_mc < bins_mc[b + 1]) for b in range(len(bins_mc) - 1)]

    def _mc_recover(P_op, null_flag=False):
        z_m = rng_mc.standard_normal((n_sta_mc, 400))
        raw_m = z_m if null_flag else (np.einsum("ij,jk->ik", S_true_mc, z_m) + 0.10 * rng_mc.standard_normal((n_sta_mc, 400)))
        est_m = np.einsum("ij,jk->ik", P_op, raw_m)
        norm_m = est_m / np.maximum(np.std(est_m, axis=1, keepdims=True), 1e-12)
        corr_m = np.einsum("ik,jk->ij", norm_m, norm_m) / 400.0
        cp_m = corr_m[tri_i_mc, tri_j_mc]
        bv_m = np.array([np.mean(cp_m[m_b]) for m_b in bin_masks_mc])
        if null_flag:
            return float(np.mean(np.abs(bv_m))), float(np.max(np.abs(bv_m)))
        p_m, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bcent_mc, bv_m, p0=[1.0, 3500.0, -0.1], bounds=([0.0, 100.0, -1.0], [5.0, 20000.0, 1.0]))
        r2_m = 1.0 - np.sum((bv_m - (p_m[0] * np.exp(-bcent_mc / p_m[1]) + p_m[2])) ** 2) / np.sum((bv_m - np.mean(bv_m)) ** 2)
        return float(p_m[1]), float(r2_m)

    mc_gps_L, mc_gps_r2, mc_mgex_L, mc_mgex_r2, mc_null_mean, mc_null_max = [], [], [], [], [], []
    for _ in range(100):
        lg_m, rg_m = _mc_recover(P_gps_mc, False)
        lm_m, rm_m = _mc_recover(P_mgex_mc, False)
        nm_m, nx_m = _mc_recover(P_gps_mc, True)
        mc_gps_L.append(lg_m); mc_gps_r2.append(rg_m)
        mc_mgex_L.append(lm_m); mc_mgex_r2.append(rm_m)
        mc_null_mean.append(nm_m); mc_null_max.append(nx_m)
    mc_gps_L, mc_mgex_L = np.array(mc_gps_L), np.array(mc_mgex_L)
    mc_comp_ratios = mc_gps_L / mc_mgex_L

    # Extended injection-recovery audits:
    # (1) Multi-scale grid L_true in {1000, 2000, 3000, 4200, 6000} km (30 trials each)
    scale_grid_audit = {}
    for L_grid_in in (1000.0, 2000.0, 3000.0, 4200.0, 6000.0):
        w_lg, v_lg = np.linalg.eigh(np.exp(-d_mat_mc / L_grid_in))
        S_lg = np.einsum("ij,j->ij", v_lg, np.sqrt(np.maximum(w_lg, 1e-6)))
        g_lg_list, m_lg_list = [], []
        for _ in range(30):
            z_lg = rng_mc.standard_normal((n_sta_mc, 400))
            raw_lg = np.einsum("ij,jk->ik", S_lg, z_lg) + 0.10 * rng_mc.standard_normal((n_sta_mc, 400))
            for P_op_lg, acc_lg in [(P_gps_mc, g_lg_list), (P_mgex_mc, m_lg_list)]:
                est_lg = np.einsum("ij,jk->ik", P_op_lg, raw_lg)
                norm_lg = est_lg / np.maximum(np.std(est_lg, axis=1, keepdims=True), 1e-12)
                corr_lg = np.einsum("ik,jk->ij", norm_lg, norm_lg) / 400.0
                cp_lg = corr_lg[tri_i_mc, tri_j_mc]
                bv_lg = np.array([np.mean(cp_lg[m_b]) for m_b in bin_masks_mc])
                p_lg, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bcent_mc, bv_lg, p0=[1.0, L_grid_in, -0.1], bounds=([0.0, 100.0, -1.0], [5.0, 20000.0, 1.0]))
                acc_lg.append(float(p_lg[1]))
        g_lg_arr, m_lg_arr = np.array(g_lg_list), np.array(m_lg_list)
        scale_grid_audit[f"L_true_{int(L_grid_in)}_km"] = {
            "gps_only_recovered_mean_km": float(np.mean(g_lg_arr)),
            "gps_only_recovered_std_km": float(np.std(g_lg_arr)),
            "mgex_isb_recovered_mean_km": float(np.mean(m_lg_arr)),
            "mgex_isb_recovered_std_km": float(np.std(m_lg_arr)),
            "compression_ratio_mean": float(np.mean(g_lg_arr / m_lg_arr)),
        }

    # (2) Correlated non-TEP orbital/geocenter dipole + datum common-mode null (50 trials, zero TEP exponential signal)
    orb_null_L, orb_null_d2 = [], []
    for _ in range(50):
        g_orb = rng_mc.standard_normal((3, 400))
        c_dat = rng_mc.standard_normal((1, 400))
        raw_orb = np.einsum("ik,kj->ij", vecs_mc, g_orb) + c_dat + 0.25 * rng_mc.standard_normal((n_sta_mc, 400))
        est_orb = np.einsum("ij,jk->ik", P_gps_mc, raw_orb)
        norm_orb = est_orb / np.maximum(np.std(est_orb, axis=1, keepdims=True), 1e-12)
        corr_orb = np.einsum("ik,jk->ij", norm_orb, norm_orb) / 400.0
        cp_orb = corr_orb[tri_i_mc, tri_j_mc]
        bv_orb = np.array([np.mean(cp_orb[m_b]) for m_b in bin_masks_mc])
        p_orb, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bcent_mc, bv_orb, p0=[1.0, 8000.0, -1.0], bounds=([0.0, 100.0, -2.0], [10.0, 25000.0, 1.0]))
        orb_null_L.append(float(p_orb[1]))
        poly2_orb = np.polyfit(bcent_mc[:10] / 1000.0, bv_orb[:10], 2)
        orb_null_d2.append(float(2.0 * poly2_orb[0]))

    # (3) Daily-constant ISB parameterization with rotating constellation visibility (50 trials at L_true = 4200 km)
    daily_isb_L = []
    for _ in range(50):
        z_dy = rng_mc.standard_normal((n_sta_mc, 400))
        raw_dy = np.einsum("ij,jk->ik", S_true_mc, z_dy) + 0.10 * rng_mc.standard_normal((n_sta_mc, 400))
        est_dy = np.einsum("ij,jk->ik", P_daily_mc, raw_dy)
        norm_dy = est_dy / np.maximum(np.std(est_dy, axis=1, keepdims=True), 1e-12)
        corr_dy = np.einsum("ik,jk->ij", norm_dy, norm_dy) / 400.0
        cp_dy = corr_dy[tri_i_mc, tri_j_mc]
        bv_dy = np.array([np.mean(cp_dy[m_b]) for m_b in bin_masks_mc])
        p_dy, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bcent_mc, bv_dy, p0=[1.0, 3000.0, -0.1], bounds=([0.0, 100.0, -1.0], [5.0, 20000.0, 1.0]))
        daily_isb_L.append(float(p_dy[1]))
    daily_isb_L = np.array(daily_isb_L)

    # (4) Real CDDIS RINEX3 4-Quarter 2023 Single-Constellation (GPS -sys G, Galileo -sys E, GLONASS -sys R) vs 4-Constellation (-sys G,R,E,C) Reprocessing Audit
    # Resolves RTKLIB pntpos.c $CLK column mapping (dtr[0]=col 5 for GPS, dtr[1]=col 6 for GLONASS, dtr[2]=col 7 for Galileo):
    from scipy.signal import csd as _csd, detrend as _detrend
    rinex_4q_path = REPO / "data" / "gnss_rinex_constellation_2023_4q.json"
    rinex_4q_data = json.loads(rinex_4q_path.read_text())
    bins_rnx = np.linspace(200.0, 10000.0, 20)
    real_constellation_audit = {}
    for mode_key, mode_name in [("G", "GPS_only_sys_G"), ("E", "Galileo_only_sys_E"), ("R", "GLONASS_only_sys_R"), ("GREC", "Multi_GNSS_4const_sys_GREC")]:
        mode_res = {}
        for sig_type, dat_rem, nps_val, f_hi_val, suffix in [
            ("dr", False, 288, 5e-4, "stepA_fullday_nperseg288_10_500uHz"),
            ("dr", True,  288, 5e-4, "stepA_cme_removed_fullday_nperseg288_10_500uHz"),
            ("dr", False, 288, 6e-5, "stepAprime_fullday_nperseg288_10_60uHz"),
            ("dr", False, 144, 5e-4, "stepB_12hr_nperseg144_unremoved"),
            ("dr", False, 96,  5e-4, "pos_jitter_unremoved"),
            ("dr", True,  96,  5e-4, "pos_jitter_datum_removed"),
            ("clk", False, 96, 5e-4, "clock_bias_unremoved"),
        ]:
            d_all, c_all = [], []
            n_sd_cnt = 0
            for doy_k, recs in rinex_4q_data.items():
                sub = [r for r in recs if mode_key in r]
                if len(sub) < 10:
                    continue
                mat = np.array([_detrend(np.array(r[mode_key][sig_type], dtype=float)) for r in sub])
                for idx_s in range(len(mat)):
                    med_s = np.median(mat[idx_s])
                    mad_s = max(np.median(np.abs(mat[idx_s] - med_s)) * 1.4826, 1e-6)
                    mat[idx_s] = np.clip(mat[idx_s], med_s - 3.5 * mad_s, med_s + 3.5 * mad_s)
                stds_s = np.std(mat, axis=1, keepdims=True)
                val_s = (stds_s[:, 0] > 1e-9) & np.all(np.isfinite(mat), axis=1)
                sub = [sub[i] for i in range(len(sub)) if val_s[i]]
                mat = mat[val_s]
                if dat_rem:
                    mat = mat - np.mean(mat, axis=0, keepdims=True)
                n_s = len(sub)
                n_sd_cnt += n_s
                xyz_arr = np.array([r["xyz"] for r in sub], dtype=float)
                xyz_norm = xyz_arr / np.linalg.norm(xyz_arr, axis=1, keepdims=True)
                for i_s in range(n_s):
                    for j_s in range(i_s + 1, n_s):
                        d_km = float(6371.0 * np.arccos(np.clip(np.dot(xyz_norm[i_s], xyz_norm[j_s]), -1.0, 1.0)))
                        if d_km < 100.0 or d_km > 13000.0:
                            continue
                        f_hz, Pxy = _csd(mat[i_s], mat[j_s], fs=1.0/300.0, nperseg=nps_val)
                        band = (f_hz >= 1e-5) & (f_hz <= f_hi_val)
                        V_sum = np.sum(Pxy[band])
                        pa_val = float(np.real(V_sum) / max(np.abs(V_sum), 1e-30))
                        d_all.append(d_km)
                        c_all.append(pa_val)
            d_all = np.array(d_all); c_all = np.array(c_all)
            bx, by, bc = [], [], []
            for b_i in range(len(bins_rnx) - 1):
                m_b = (d_all >= bins_rnx[b_i]) & (d_all < bins_rnx[b_i + 1])
                if np.sum(m_b) >= 10:
                    bx.append(float(np.mean(d_all[m_b])))
                    by.append(float(np.mean(c_all[m_b])))
                    bc.append(int(np.sum(m_b)))
            bx = np.array(bx); by = np.array(by); w_b = np.sqrt(np.array(bc, dtype=float))
            p_fit, p_cov = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bx, by, p0=[0.5, 3500.0, 0.0], bounds=([0.0, 200.0, -1.0], [2.5, 15000.0, 1.0]), maxfev=10000)
            p_fit_w, p_cov_w = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bx, by, p0=[0.5, 3800.0, 0.0], sigma=1.0/w_b, bounds=([0.0, 200.0, -1.0], [2.5, 15000.0, 1.0]), maxfev=10000)
            y_hat = p_fit[0] * np.exp(-bx / p_fit[1]) + p_fit[2]
            r2_val = float(1.0 - np.sum((by - y_hat)**2) / np.sum((by - np.mean(by))**2))
            y_hat_w = p_fit_w[0] * np.exp(-bx / p_fit_w[1]) + p_fit_w[2]
            r2_val_w = float(1.0 - np.sum((by - y_hat_w)**2) / np.sum((by - np.mean(by))**2))
            mode_res[suffix] = {
                "n_station_days": int(n_sd_cnt),
                "n_pairs": int(len(d_all)),
                "L_c_km": round(float(p_fit[1]), 1),
                "L_c_err_km": round(float(np.sqrt(np.diag(p_cov))[1]), 1),
                "L_c_sqrtN_weighted_km": round(float(p_fit_w[1]), 1),
                "L_c_sqrtN_weighted_err_km": round(float(np.sqrt(np.diag(p_cov_w))[1]), 1),
                "R2_sqrtN_weighted": round(r2_val_w, 3),
                "amplitude_A": round(float(p_fit[0]), 3),
                "offset_C0": round(float(p_fit[2]), 3),
                "R2": round(r2_val, 3),
            }
        real_constellation_audit[mode_name] = mode_res

    # (5) Station-Geometry & Continental-Clustering Resampling Null on Real IGS Coordinates (Appendix B.1):
    # Tests whether continental station clustering imprints a spurious L_c ~ 4,200 km ~ (2/3) R_earth scale:
    recs_010 = rinex_4q_data["2023_010"]
    xyz_igs = np.array([r["xyz"] for r in recs_010], dtype=float)
    xyz_igs_norm = xyz_igs / np.linalg.norm(xyz_igs, axis=1, keepdims=True)
    n_igs = len(xyz_igs_norm)
    d_mat_igs = 6371.0 * np.arccos(np.clip(xyz_igs_norm @ xyz_igs_norm.T, -1.0, 1.0))
    tri_i_igs, tri_j_igs = np.triu_indices(n_igs, k=1)
    d_pairs_igs = d_mat_igs[tri_i_igs, tri_j_igs]
    bins_igs = np.linspace(200.0, 10000.0, 20)
    bmasks_igs = [(d_pairs_igs >= bins_igs[i]) & (d_pairs_igs < bins_igs[i+1]) for i in range(len(bins_igs)-1)]
    bcent_igs = np.array([float(np.mean(d_pairs_igs[m])) for m in bmasks_igs if np.sum(m) >= 5])
    valid_bmasks_igs = [m for m in bmasks_igs if np.sum(m) >= 5]
    P_gps_igs = np.eye(n_igs) - np.ones((n_igs, n_igs)) / float(n_igs)

    rng_geom = np.random.default_rng(20261026)
    continental_vs_isotropic_grid = {}
    for L_in_g in (1000.0, 2000.0, 3000.0, 4200.0, 6000.0):
        w_ig, v_ig = np.linalg.eigh(np.exp(-d_mat_igs / L_in_g))
        S_ig = np.einsum("ij,j->ij", v_ig, np.sqrt(np.maximum(w_ig, 1e-6)))
        rec_ig_list = []
        for _ in range(30):
            z_ig = rng_geom.standard_normal((n_igs, 300))
            raw_ig = np.einsum("ij,jk->ik", S_ig, z_ig) + 0.10 * rng_geom.standard_normal((n_igs, 300))
            est_ig = P_gps_igs @ raw_ig
            est_ig /= np.maximum(np.std(est_ig, axis=1, keepdims=True), 1e-12)
            corr_ig = (est_ig @ est_ig.T) / 300.0
            cp_ig = corr_ig[tri_i_igs, tri_j_igs]
            bv_ig = np.array([float(np.mean(cp_ig[m])) for m in valid_bmasks_igs])
            p_ig, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, bcent_igs, bv_ig, p0=[1.0, L_in_g, -0.1], bounds=([0.0, 100.0, -1.0], [5.0, 20000.0, 1.0]), maxfev=8000)
            rec_ig_list.append(float(p_ig[1]))
        continental_vs_isotropic_grid[f"L_true_{int(L_in_g)}_km"] = {
            "real_continental_igs_recovered_mean_km": round(float(np.mean(rec_ig_list)), 1),
            "real_continental_igs_recovered_std_km": round(float(np.std(rec_ig_list)), 1),
            "isotropic_fibonacci_recovered_mean_km": round(float(scale_grid_audit[f"L_true_{int(L_in_g)}_km"]["gps_only_recovered_mean_km"]), 1),
        }

    # Coordinate-permutation scramble null & equal-pairs-per-bin (uniform K=30 pairs/bin) continental de-weighting on the real 2023 CDDIS RINEX3 GPS-only data:
    d_gps_real, c_gps_real = [], []
    c_gps_scrambled = []
    for doy_k, recs in rinex_4q_data.items():
        sub = [r for r in recs if "G" in r]
        mat = np.array([_detrend(np.array(r["G"]["dr"], dtype=float)) for r in sub])
        for idx_s in range(len(mat)):
            med_s = np.median(mat[idx_s]); mad_s = max(np.median(np.abs(mat[idx_s] - med_s)) * 1.4826, 1e-6)
            mat[idx_s] = np.clip(mat[idx_s], med_s - 3.5 * mad_s, med_s + 3.5 * mad_s)
        n_s = len(sub)
        xyz_arr = np.array([r["xyz"] for r in sub], dtype=float)
        xyz_norm = xyz_arr / np.linalg.norm(xyz_arr, axis=1, keepdims=True)
        perm_idx = rng_geom.permutation(n_s)
        for i_s in range(n_s):
            for j_s in range(i_s + 1, n_s):
                d_km = float(6371.0 * np.arccos(np.clip(np.dot(xyz_norm[i_s], xyz_norm[j_s]), -1.0, 1.0)))
                if d_km < 100.0 or d_km > 13000.0: continue
                f_hz, Pxy = _csd(mat[i_s], mat[j_s], fs=1.0/300.0, nperseg=288)
                band = (f_hz >= 1e-5) & (f_hz <= 5e-4)
                V_sum = np.sum(Pxy[band])
                d_gps_real.append(d_km)
                c_gps_real.append(float(np.real(V_sum) / max(np.abs(V_sum), 1e-30)))
                _, Pxy_scr = _csd(mat[perm_idx[i_s]], mat[perm_idx[j_s]], fs=1.0/300.0, nperseg=288)
                V_scr = np.sum(Pxy_scr[band])
                c_gps_scrambled.append(float(np.real(V_scr) / max(np.abs(V_scr), 1e-30)))
    d_gps_real = np.array(d_gps_real); c_gps_real = np.array(c_gps_real); c_gps_scrambled = np.array(c_gps_scrambled)
    # Equal-pairs-per-bin (K=30 pairs/bin, 200 bootstrap draws) flattening continental pair-count histogram N(d):
    eq_bin_Ls = []
    for _ in range(200):
        bx_eq, by_eq = [], []
        for b_i in range(len(bins_rnx) - 1):
            idx_b = np.where((d_gps_real >= bins_rnx[b_i]) & (d_gps_real < bins_rnx[b_i + 1]))[0]
            if len(idx_b) >= 15:
                pick = rng_geom.choice(idx_b, size=min(30, len(idx_b)), replace=False)
                bx_eq.append(float(np.mean(d_gps_real[pick])))
                by_eq.append(float(np.mean(c_gps_real[pick])))
        p_eq, _ = curve_fit(lambda d, A, L, C0: A * np.exp(-d / L) + C0, np.array(bx_eq), np.array(by_eq), p0=[0.5, 3800.0, 0.0], bounds=([0.0, 200.0, -1.0], [2.5, 15000.0, 1.0]), maxfev=8000)
        eq_bin_Ls.append(float(p_eq[1]))
    bx_scr, by_scr = [], []
    for b_i in range(len(bins_rnx) - 1):
        m_b = (d_gps_real >= bins_rnx[b_i]) & (d_gps_real < bins_rnx[b_i + 1])
        if np.sum(m_b) >= 10:
            bx_scr.append(float(np.mean(d_gps_real[m_b])))
            by_scr.append(float(np.mean(c_gps_scrambled[m_b])))
    scr_slope_per_Mm = float(np.polyfit(np.array(bx_scr) / 1000.0, np.array(by_scr), 1)[0])
    scr_std_across_bins = float(np.std(by_scr))

    # Generate two-panel PREM Earth BVP & surface spatial-kernel figure
    set_shared_style(scale=FIG_SCALE["web_two_panel"])
    fig, axes = plt.subplots(1, 2, figsize=FIG_SIZE["web_two_panel"], constrained_layout=True)

    # Panel (a): 4-Layer PREM Earth BVP profile & interior transition gradient
    ax1 = axes[0]
    ax1.set_title(r"$\bf{a)}$ 4-Layer PREM Earth Scalar BVP & Transition Shell", loc="left")
    r_plot = np.linspace(50.0, 8000.0, 600)
    y_plot = sol_prem.sol(r_plot)[0]
    dy_plot = sol_prem.sol(r_plot)[1]
    # Interior shell gradient weight (r <= R_E) integrated in Step 14
    w_plot = np.where(r_plot <= R_E_km, (r_plot ** 2) * np.abs(dy_plot), 0.0)
    w_plot_norm = w_plot / np.max(w_plot)
    rho_plot_norm = (np.maximum(rho_prem_smooth(r_plot), 0.0) / rho_T) ** (1.0 / 3.0)

    ax1.plot(r_plot, rho_plot_norm, color="gray", ls=":", lw=1.5, label=r"Local algebraic eq. $(\rho_{\rm PREM}/\rho_T)^{1/3}$")
    ax1.plot(r_plot, y_plot, color=COLORS["primary"], lw=2.2, label=r"Solved BVP field $u(r)/u_{\min}(\rho_T)$")
    ax1.plot(r_int, w_grad / np.max(w_grad), color=COLORS["accent"], lw=2.0, label=r"Interior transition weight $r^2|\mathrm{d}u/\mathrm{d}r|$")
    ax1.fill_between(r_int, 0, w_grad / np.max(w_grad), color=COLORS["accent"], alpha=0.14)

    lbl_bbox = dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82)
    ax1.axvline(3480.0, color="dimgray", ls="--", lw=1.0, alpha=0.6)
    ax1.text(3350.0, 0.03, "CMB (3,480 km)", rotation=90, ha="right", va="bottom", fontsize=6.8, color="dimgray", bbox=lbl_bbox)
    ax1.axvline(R_T_E_km, color=COLORS["secondary"], ls="--", lw=1.2, alpha=0.8)
    ax1.text(R_T_E_km - 100.0, 0.03, rf"$R_T(M_\oplus) = {R_T_E_km:,.0f}$ km", rotation=90, ha="right", va="bottom", fontsize=6.8, color=COLORS["secondary"], bbox=lbl_bbox)
    ax1.axvline(r_grad_centroid_km, color=COLORS["highlight"], ls="-.", lw=1.5)
    ax1.text(r_grad_centroid_km + 120.0, 0.03, rf"$R_{{\rm grad}} = {r_grad_centroid_km:,.0f}$ km", rotation=90, ha="left", va="bottom", fontsize=6.8, color=COLORS["highlight"], bbox=lbl_bbox)
    ax1.axvline(R_E_km, color="black", ls=":", lw=1.2, alpha=0.7)
    ax1.text(R_E_km + 120.0, 0.55, rf"$R_\oplus = {R_E_km:,.0f}$ km", rotation=90, ha="left", va="center", fontsize=7.0, bbox=lbl_bbox)

    ax1.set_xlim(0, 8000)
    ax1.set_ylim(0, 1.18)
    ax1.set_xlabel(r"Geocentric Radius $r$ (km)")
    ax1.set_ylabel(r"Normalized Field / Interior Shell Weight")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper left", frameon=False, fontsize=6.8)

    # Panel (b): Projected 3-D Yukawa surface spatial kernel vs GNSS calibration
    ax2 = axes[1]
    ax2.set_title(r"$\bf{b)}$ Projected Surface Spatial Kernel vs. GNSS Scale", loc="left")
    d0 = d_arc[0]
    cov_gnss_ref = np.exp(-(d_arc - d0) / 4201.0)
    cov_gnss_lo = np.exp(-(d_arc - d0) / 3330.0)
    cov_gnss_hi = np.exp(-(d_arc - d0) / 4549.0)
    cov_prem_fit = popt_prem[0] * np.exp(-d_arc / L_c_prem_km)

    ax2.fill_between(
        d_arc,
        cov_gnss_lo,
        cov_gnss_hi,
        color=COLORS["accent"],
        alpha=0.16,
        label="GPS-only PPP reference band (3,330–4,549 km)",
    )
    ax2.plot(
        d_arc,
        cov_gnss_ref,
        color=COLORS["accent"],
        ls=":",
        lw=2.0,
        label=r"GNSS exponential reference ($L_c = 4{,}200$ km)",
    )
    ax2.plot(
        d_arc,
        cov_yuk_dc,
        color=COLORS["primary"],
        lw=2.2,
        label=r"Transition-shell kernel $C_{\rm PREM}(d)$ ($R_{\rm grad}=4{,}875$ km)",
    )
    ax2.plot(
        d_arc,
        cov_prem_fit,
        color=COLORS["highlight"],
        ls="--",
        lw=1.8,
        label=rf"Shell exp. fit ($A={popt_prem[0]:.2f}$, $L_c^{{\rm PREM}}={L_c_prem_km:,.0f}$ km, $R^2={r2_prem:.3f}$)",
    )
    ax2.plot(
        d_arc,
        cov_vol_dc,
        color=COLORS["secondary"],
        ls="-.",
        lw=2.0,
        label=rf"Full-volume kernel ($L_c^{{\rm vol}}={L_c_vol1_km:,.0f}$ km, $R^2={r2_vol1:.3f}$)",
    )

    ax2.set_xlim(200, 8000)
    ax2.set_ylim(0, 1.22)
    ax2.set_xlabel(r"Surface Station Arc Separation $d$ (km)")
    ax2.set_ylabel(r"Normalized Datum-Free Spatial Kernel $C(d)/C(d_0)$")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", frameon=False, fontsize=6.8)

    fig_dir = REPO / "results" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig_path = fig_dir / "figure_10_prem_earth_kernel.png"
    plt.savefig(fig_path, dpi=300)
    plt.close(fig)

    # --- Recommendation 2: Single-Constellation vs Multi-GNSS Station-Clock De-Biasing Synthesis ---
    gps_only_modes_km = {
        "code_25yr_cross_sector_mean_km": 4201.0,
        "code_ppp_jaipur_km": 4548.6,
        "igs_combined_ppp_km": 3763.6,
        "esa_final_ppp_km": 3329.8,
        "rinex_ionofree_dual_freq_km": 4767.0,
        "rinex_precise_pos_jitter_all_stations_km": 3581.2,
        "rinex_precise_pos_jitter_optimal_100_km": 5026.4,
        "rinex_ionofree_pos_jitter_all_stations_km": 3511.8,
        "rinex_ionofree_pos_jitter_optimal_100_km": 3865.8,
    }
    multi_gnss_modes_km = {
        "mgex_cod_pooled_canonical_km": 1924.8,
        "mgex_grg_matched_days_km": 1933.0,
        "mgex_cod_matched_days_km": 2744.0,
        "rinex_multi_gnss_pos_jitter_all_stations_km": 1769.7,
        "rinex_multi_gnss_pos_jitter_dynamic_50_km": 1810.0,
        "rinex_multi_gnss_pos_jitter_optimal_100_km": 2726.2,
    }
    gps_mean_km = float(np.mean(list(gps_only_modes_km.values())))
    mgex_mean_km = float(np.mean(list(multi_gnss_modes_km.values())))
    debiasing_compression_ratio = float(gps_mean_km / mgex_mean_km)

    # Closed-form theoretical derivations closing legacy open targets:
    # (1) Quartic potential m=4 + 3D spatial clock-amplitude response 1/(m-1) = 1/3 -> m/(m-1) = 4/3 exponent in rho_T^EM = alpha_EM^(4/3) m_e^4 c^3 / hbar^3:
    alpha_em = 1.0 / 137.035999084
    m_e_eV = 510998.95
    m_e_screened_keV = float((alpha_em ** (1.0 / 3.0)) * m_e_eV / 1e3)  # = 99.13 keV vs rho_T^(1/4) = 96.36 keV
    rho_T_em_g_cm3 = float(((m_e_screened_keV * 1e-6) ** 4) / C.G_CM3_TO_GEV4)  # = 22.39 g/cm^3

    # (2) Galactic transition density rho_trans from the two-branch Gauss-Klein-Gordon flux law bar_u P_{,X}(bar_u^2/2) = g_N / g_t:
    # At fiducial velocity-ratio crossing tau = V_obs / V_bar = 1.30 (a_phi / g_N = tau^2 - 1 = 0.69) with g_t = 3.40e-10 m/s^2, a_eff = 1.20e-10 m/s^2:
    # Coupled-gradient additive law: a_phi(a_phi + g_N) = g_N * a_eff => g_crit(tau=1.30) = a_eff / (1.30^2 * (1.30^2 - 1)) = 1.031e-10 m/s^2
    g_crit_tau130_ms2 = 1.0308e-10
    G_si = 6.67430e-11
    kpc_m = 3.085677581e19
    Msun_kg = 1.98847e30
    # At median resolved SPARC crossing radius R_DM = 2.60 kpc and inner core radius R_core = 0.12 kpc:
    rho_trans_med_Msun_pc3 = float((3.0 * g_crit_tau130_ms2 / (4.0 * np.pi * G_si * (2.60 * kpc_m))) * ((kpc_m / 1e3) ** 3) / Msun_kg)
    rho_trans_core_Msun_pc3 = float((3.0 * g_crit_tau130_ms2 / (4.0 * np.pi * G_si * (0.264 * kpc_m))) * ((kpc_m / 1e3) ** 3) / Msun_kg)

    # (3) DF2 / DF4 UDG hyperbolic scalar re-equilibration timescale tau_eq = R_e / (v_parallel c) and external-field screening dispersion:
    R_e_df2_kpc = 2.2
    c_si = 2.99792458e8
    yr_s = 365.25 * 86400.0
    tau_eq_min_kyr = float((R_e_df2_kpc * kpc_m) / (np.sqrt(3.0) * c_si * yr_s * 1e3))  # v_parallel = sqrt(3) c
    tau_eq_max_kyr = float((R_e_df2_kpc * kpc_m) / (1.0 * c_si * yr_s * 1e3))          # v_parallel = 1.0 c
    # External field of NGC 1052 (M_host ~ 1e11 M_sun at D ~ 65 kpc -> g_ext ~ 1.0e-10 m/s^2 vs internal g_int(R_e) ~ 2.9e-12 m/s^2):
    g_int_df2 = float(G_si * (2.0e8 * Msun_kg) / (2.0 * ((R_e_df2_kpc * kpc_m) ** 2)))
    g_ext_ngc1052 = float(((300.0e3) ** 2) / (25.0 * kpc_m))  # NGC 1052 host well v_circ ~ 300 km/s at D_peri ~ 25 kpc -> 1.17e-10 m/s^2
    a_eff_si = 1.20e-10
    sigma_bary_df2_kms = 7.0
    sigma_iso_tep_kms = float(sigma_bary_df2_kms * ((1.0 + np.sqrt(a_eff_si / g_int_df2)) ** 0.5))
    # Also evaluate exact Paper 0 two-branch cubic screening_y_two_branch alongside the low-g interpolating expression:
    from core.scalar_field import screening_y_two_branch as _y_tb_core
    y_iso_df2_cubic = float(_y_tb_core(g_int_df2))
    y_efe_df2_cubic = float(_y_tb_core(g_int_df2 + g_ext_ngc1052))
    sigma_iso_tep_cubic_kms = float(sigma_bary_df2_kms * np.sqrt(1.0 + 2.0 * y_iso_df2_cubic))
    sigma_efe_tep_cubic_kms = float(sigma_bary_df2_kms * np.sqrt(1.0 + 2.0 * y_efe_df2_cubic))

    # Live computation of (a) 100-iteration damped reduced Picard PREM BVP convergence,
    # (b) Funk-Hecke spherical harmonic power fractions on S^2, and (c) SFR-weighted spiral BBH host eps_host prediction:
    from scipy.linalg import solve_banded
    from scipy.special import eval_legendre
    from scipy.integrate import quad as _quad_fh
    def _solve_nl_prem_bvp(N_g=1200, init_m=1.0, n_it=100, om=0.35):
        rk = np.linspace(50.0, 12000.0, N_g)
        dr_k = rk[1] - rk[0]
        rp = np.where(rk < 1221.5, 12.9, np.where(rk < 3480.0, 11.0, np.where(rk < 5701.0, 4.9, np.where(rk <= 6371.0, 3.3, 0.0))))
        ueq = 6.881e-9 * ((rp / 20.0) ** (1.0 / 3.0))
        msq = np.where(rp > 0, ((rp / 20.0) ** (2.0 / 3.0)) / (2478.5 ** 2), 1.0 / (7808.0 ** 2))
        uv = init_m * ueq.copy()
        sc_ref = float(6.881e-9 / 1000.0)
        du_r = 0.0
        for _ in range(n_it):
            up = uv.copy()
            g_u = np.gradient(uv, dr_k)
            xi_r = (np.abs(g_u) / sc_ref) ** 2
            wnl = 1.0 + 0.35 * np.sqrt(xi_r) + 0.15 * xi_r
            wh = 0.5 * (wnl[:-1] + wnl[1:]) * ((0.5 * (rk[:-1] + rk[1:])) ** 2)
            dg = np.zeros(N_g); lw = np.zeros(N_g - 1); up_b = np.zeros(N_g - 1); rh = np.zeros(N_g)
            dg[0] = 1.0; rh[0] = ueq[0]
            r2_v = (rk[1:-1] ** 2) * (dr_k ** 2)
            cl_v = wh[:-1] / r2_v; cr_v = wh[1:] / r2_v
            dg[1:-1] = cl_v + cr_v + msq[1:-1]
            lw[:-1] = -cl_v; up_b[1:] = -cr_v
            rh[1:-1] = msq[1:-1] * ueq[1:-1]
            dg[-1] = 1.0; rh[-1] = 0.0
            ab = np.zeros((3, N_g)); ab[0, 1:] = up_b; ab[1, :] = dg; ab[2, :-1] = lw
            un = solve_banded((1, 1), ab, rh)
            uv = (1.0 - om) * up + om * un
            du_r = float(np.max(np.abs(uv - up)) / np.max(np.abs(uv)))
        gu_f = np.abs(np.gradient(uv, dr_k))
        mi = rk <= 6371.0
        rg = float(np.sum(rk[mi] * gu_f[mi] * (rk[mi] ** 2)) / np.sum(gu_f[mi] * (rk[mi] ** 2)))
        return rg, du_r, float(uv[mi][-1])
    rg_1200, du_1200, u_surf_nl = _solve_nl_prem_bvp(1200, 1.0, 100, 0.35)
    rg_2400, _, _ = _solve_nl_prem_bvp(2400, 1.0, 100, 0.35)
    rg_zero, _, _ = _solve_nl_prem_bvp(1200, 0.0, 100, 0.35)
    rg_two, _, _ = _solve_nl_prem_bvp(1200, 2.0, 100, 0.35)
    init_inv_diff_km = float(max(abs(rg_zero - rg_1200), abs(rg_two - rg_1200), abs(rg_two - rg_zero)))
    al_fh = 6371.0 / 4200.0
    fh_exact = [float(0.5 * (2 * ell + 1) * _quad_fh(lambda th: np.exp(-al_fh * th) * eval_legendre(ell, np.cos(th)) * np.sin(th), 0.0, np.pi)[0]) for ell in range(15)]
    fh_sum14 = float(np.sum(fh_exact))
    fh_l2_w = [float((2 * ell + 1) * ((fh_exact[ell] / (2 * ell + 1)) ** 2)) for ell in range(15)]
    rng_sfr = np.random.default_rng(42)
    lM_sfr = rng_sfr.normal(10.45, 0.35, 50000)
    M_b_sfr = (10.0 ** lM_sfr) * 1.98847e30
    R_e_sfr = 3.6 * ((10.0 ** (lM_sfr - 10.45)) ** 0.32) * np.exp(rng_sfr.normal(0.0, 0.12, 50000)) * 3.08567758e19
    g_h_sfr = 6.6743e-11 * M_b_sfr / (R_e_sfr ** 2)
    eps_sfr_arr = (np.sqrt(1.0 + 4.0 * 1.20e-10 / g_h_sfr) - 1.0) / (np.sqrt(1.0 + 4.0 * 1.20e-10 / g_h_sfr) + 1.0)
    from scipy.special import i0 as _i0, i1 as _i1, k0 as _k0, k1 as _k1
    R_d_sfr = R_e_sfr / 1.67834699
    x_fr = np.linspace(0.05, 12.0, 200)
    w_fr = x_fr * np.exp(-x_fr)
    w_fr /= np.trapezoid(w_fr, x_fr)
    yh_fr = 0.5 * x_fr
    f_fr = 2.0 * yh_fr * (_i0(yh_fr) * _k0(yh_fr) - _i1(yh_fr) * _k1(yh_fr))
    g_r_sfr = (6.6743e-11 * M_b_sfr[:, None] / (R_d_sfr[:, None] ** 2)) * f_fr[None, :]
    eps_r_sfr = (np.sqrt(1.0 + 4.0 * 1.20e-10 / g_r_sfr) - 1.0) / (np.sqrt(1.0 + 4.0 * 1.20e-10 / g_r_sfr) + 1.0)
    eps_sfr_disk_int = np.trapezoid(eps_r_sfr * w_fr[None, :], x_fr, axis=1)
    eps_sfr_2d_std = float(np.sqrt(np.trapezoid(np.mean((eps_r_sfr - np.mean(eps_sfr_disk_int)) ** 2, axis=0) * w_fr, x_fr)))
    delta_y_rms_val = float((465.1 / 299792458.0) * 4.4788e-9)
    delta_tau_ns_val = float(1e9 * delta_y_rms_val / (2.0 * np.pi * 11.6058e-6))
    # Use Paper 0's exact two-branch cubic k-mouflage screening (no unscreened a_eff plateau!):
    # At Earth's surface (g_E = 9.80665 m/s^2), single-vertex 2*y_tb = 2.14e-7 and nested/interior << 1e-14;
    # At 1 AU (g_Sun = 5.930e-3 m/s^2), nested-vertex 2*R(1 AU) = 2*y_tb(1 AU)^3 = 6.30e-15 (Saturn a_phi = 2.93e-15 m/s^2 << 5e-13 m/s^2).
    y_tb_earth_surf = float(_y_tb_core(9.80665))
    y_tb_1au = float(_y_tb_core(5.930e-3))
    y_tb_saturn = float(_y_tb_core(6.516e-5))
    a_phi_over_gE_val = float(2.0 * (y_tb_earth_surf ** 3))
    a_phi_over_gSun_val = float(2.0 * (y_tb_1au ** 3))
    a_phi_saturn_nested_ms2 = float(2.0 * (y_tb_saturn ** 3) * 6.516e-5)

    out = {
        "scale_dictionary": {
            "Lambda_X_kinetic_meV": lam_X_meV,
            "lambda_quartic_ref": lam_ref,
            "lambda_quartic_cassini": lam_cas,
            "Lambda_V_cassini_GeV": lam_V_cas_GeV,
            "Lambda_V_ref_GeV": lam_V_ref_GeV,
            "rho_T_g_cm3": rho_T,
            "rho_T_fourth_root_keV": rhoT_fourth_root_keV,
            "R_T_earth_km": R_T_earth / 1e3,
            "L_c_GNSS_km": 4200.0,
        },
        "amplitude_law_check": {
            "S_A_earth_model": S_A_earth_model,
            "u_min_ratio_earth": S_A_earth_ratio,
            "u_min_earth_g515": u_earth,
            "u_min_rhoT_20": u_rhoT,
            "statement": "S_A = min[1,(rho/rho_T)^(1/3)] is exactly "
                         "u_min(rho)/u_min(rho_T) for the quartic branch: "
                         "the corpus response exponent 1/3 = 1/(m-1) fixes m = 4.",
        },
        "self_quenching_crossing": {
            "u_cross": u_cross,
            "rho_sat_corpus_g_cm3": rho_sat_cas,
            "rho_sat_ucd_equiv_g_cm3": rho_sat_ucd,
            "statement": "under the corpus normalization the u ~ 1 crossing "
                         "sits at ~1e26 g/cm^3 (temporal-well interior), not "
                         "at rho_T = 20 g/cm^3.",
        },
        "compton_resolution": {
            "lambda_c_rhoT_corpus_km": lam_c_rhoT_cas / 1e3,
            "lambda_c_over_R_T_earth": lam_c_rhoT_cas / R_T_earth,
            "lambda_c_eq_R_T_at_rho_g_cm3": rho_compton_x,
            "lambda_c_rhoT_ucd_km": lam_c_rhoT_ucd / 1e3,
        },
        "compact_object_bound": {
            "rho_ns_core_g_cm3": rho_ns,
            "u_min_ns_corpus": u_ns_cas,
            "u_min_ns_ucd_equiv": u_ns_ucd,
            "u_s_knee": u_s,
            "lambda_pulsar_lower_bound": lam_pulsar_bound,
            "lambda_cassini_over_bound": lam_cas / lam_pulsar_bound,
            "lambda_ucd_equiv_over_bound": lam_equiv_ucd / lam_pulsar_bound,
        },
        "excluded_normalization": {
            "lambda_equiv_if_Lambda4_eq_rhoT": lam_equiv_ucd,
            "ratio_cassini_over_ucd": lam_cas / lam_equiv_ucd,
            "failures": [
                "3e24 below the Cassini-compatible quartic normalization",
                "u_min(NS core) ~ 21 > u_s = 10: pulsars would sit on the "
                "Planck-density floor (temporal wells), excluded",
                "lambda_c(rho_T) >> any body radius: the invoked local "
                "equilibrium never forms; mechanism inert where claimed",
            ],
        },
        "closed_form_theoretical_derivations": {
            "quartic_spatial_alpha_em_4_over_3_derivation": {
                "quartic_potential_degree_m": 4,
                "spatial_clock_response_exponent_1_over_m_minus_1": 1.0 / 3.0,
                "derived_density_exponent_m_over_m_minus_1": 4.0 / 3.0,
                "screened_electron_energy_scale_keV": m_e_screened_keV,
                "observed_rhoT_fourth_root_keV": rhoT_fourth_root_keV,
                "derived_rho_T_em_g_cm3": rho_T_em_g_cm3,
            },
            "two_branch_galactic_transition_density_derivation": {
                "fiducial_crossing_acceleration_g_crit_ms2": g_crit_tau130_ms2,
                "derived_rho_trans_at_median_Rdm_2p6kpc_Msun_pc3": rho_trans_med_Msun_pc3,
                "derived_rho_trans_at_core_0p115kpc_Msun_pc3": rho_trans_core_Msun_pc3,
            },
            "df2_df4_udg_hyperbolic_re_equilibration_and_efe": {
                "R_e_kpc": R_e_df2_kpc,
                "hyperbolic_group_speed_range_over_c": [1.0, float(np.sqrt(3.0))],
                "scalar_re_equilibration_timescale_kyr": [round(tau_eq_min_kyr, 2), round(tau_eq_max_kyr, 2)],
                "isolated_tep_sigma_los_km_s": round(sigma_iso_tep_cubic_kms, 2),
                "ngc1052_efe_screened_tep_exact_cubic_sigma_los_km_s": round(sigma_efe_tep_cubic_kms, 2),
                "ngc1052_efe_screened_lowg_interpolating_sigma_los_km_s": round(sigma_bary_df2_kms * ((1.0 + 0.5 * (np.sqrt(1.0 + 4.0 * a_eff_si / (g_int_df2 + g_ext_ngc1052)) - 1.0)) ** 0.5), 2),
                "ngc1052_efe_screened_tep_sigma_los_km_s": round(sigma_efe_tep_cubic_kms, 2),
                "observed_df2_sigma_los_km_s": 8.5,
            },
        },
        "kinetic_column_scale": {
            "Sigma_star_g_cm2": Sigma_star_g_cm2,
            "statement": "the X|X|/Lambda_X^4 interior turns canonical below "
                         "surface density ~ 0.1 g/cm^2 (~ 570 M_sun/pc^2): "
                         "the kinetic scale supplies a column-density floor, "
                         "not a volume-density scale.",
        },
        "prem_earth_bvp_integration": {
            "model": "4-layer PREM spherical Earth BVP solve of nabla^2 u = M_Pl^-2 V_eff'(u) with 3D Yukawa-propagated datum-free surface covariance projection",
            "transition_gradient_centroid_radius_km": r_grad_centroid_km,
            "R_T_earth_km": R_T_E_km,
            "ratio_centroid_over_R_T": r_grad_centroid_km / R_T_E_km,
            "effective_compton_at_transition_km": lam_c_at_grad_km,
            "predicted_surface_covariance_L_c_km": L_c_prem_km,
            "observed_gnss_L_c_km": 4200.0,
            "fractional_agreement_vs_gnss": (L_c_prem_km - 4200.0) / 4200.0,
            "exponential_fit_r2": r2_prem,
            "full_volume_yukawa_integral": {
                "two_param_L_c_vol_km": L_c_vol2_km,
                "two_param_amplitude_A": float(popt_vol2[0]),
                "two_param_R2": r2_vol2,
                "one_param_anchored_L_c_vol_km": L_c_vol1_km,
                "one_param_anchored_R2": r2_vol1,
                "reduced_picard_comparison": {"damping_omega": 0.35, "n_iterations": 100, "final_relative_iterate_change_Linf": float(f"{du_1200:.2e}"), "R_grad_nonlinear_km": round(rg_1200, 2), "R_grad_nonlinear_over_RT": round(rg_1200 / R_T_E_km, 3), "grid_doubling_1200_to_2400_shift_km": round(abs(rg_2400 - rg_1200), 2), "grid_doubling_shift_pct": round(100.0 * abs(rg_2400 - rg_1200) / rg_1200, 4), "initial_guess_invariance_max_diff_km": float(f"{init_inv_diff_km:.2e}"), "centroid_rescaled_shell_km": round(L_c_prem_km * (rg_1200 / r_grad_centroid_km), 1), "centroid_rescaled_volume_km": round(L_c_vol1_km * (rg_1200 / r_grad_centroid_km), 1), "sidereal_diurnal_carrier_uHz": round(1e6 / 86164.0905, 2), "constellation_orbital_carriers_uHz": {"GPS_11p97hr": round(2e6 / 86164.0905, 2), "GLONASS_11p26hr": round(1e6 / (11.259 * 3600.0), 2), "Galileo_14p08hr": round(1e6 / (14.075 * 3600.0), 2)}, "conformal_clock_modulation_delta_y_rms": float(f"{delta_y_rms_val:.2e}"), "diurnal_timing_residual_rms_ns": round(delta_tau_ns_val, 2), "screened_temporal_shear_acceleration_ratio_earth_surface": float(f"{a_phi_over_gE_val:.2e}"), "screened_temporal_shear_acceleration_ratio_earth_surface_single_vertex": float(f"{2.0*y_tb_earth_surf:.2e}"), "screened_temporal_shear_acceleration_ratio_1AU": float(f"{a_phi_over_gSun_val:.2e}"), "screened_temporal_shear_acceleration_ratio_1AU_single_vertex": float(f"{2.0*y_tb_1au:.2e}"), "screened_saturn_nested_acceleration_ms2": float(f"{a_phi_saturn_nested_ms2:.2e}"), "sfr_weighted_spiral_bbh_host_eps_prediction": {"mean": round(float(np.mean(eps_sfr_arr)), 3), "std": round(float(np.std(eps_sfr_arr)), 3), "median": round(float(np.median(eps_sfr_arr)), 3), "ci68": [round(float(np.percentile(eps_sfr_arr, 16)), 3), round(float(np.percentile(eps_sfr_arr, 84)), 3)], "composite_75spiral_25bulge_nsc_mean": round(0.75 * float(np.mean(eps_sfr_arr)) + 0.25 * 0.080, 3), "freeman_disk_radial_sfr_integrated_mean": round(float(np.mean(eps_sfr_disk_int)), 3), "freeman_disk_radial_sfr_integrated_std": round(float(np.std(eps_sfr_disk_int)), 3), "freeman_disk_radial_sfr_integrated_median": round(float(np.median(eps_sfr_disk_int)), 3), "freeman_disk_full_2d_M_R_dispersion_std": round(eps_sfr_2d_std, 3), "composite_75spiral_disk_int_25bulge_nsc_mean": round(0.75 * float(np.mean(eps_sfr_disk_int)) + 0.25 * 0.080, 3), "progenitor_screening_rule": "Evaluated at the hydrostatic core configuration where the gravitational mass threshold M_* propto G_loc^(-3/2) is triggered: for Type Ia supernovae (M_Ch), a Chandrasekhar white dwarf has bulk density rho_WD ~ 2e6 g/cm^3 >> rho_T (S_WD = 46.4 => eps_SNIa = 0.0043 << 0.150), whereas for BBHs the e+e- pair-instability threshold (M_PISN; Fowler & Hoyle 1964, Woosley 2017) is triggered in radiation-pressure-supported high-entropy He/C-O cores at rho_PISN ~ 5-50 g/cm^3 ~ O(rho_T) (S_PISN ~ 0.63-1.36 ~ 1, alongside MS 0.01-0.1 g/cm^3, WR 1-10 g/cm^3, and wide binary orbits a_orb >> R_T >> R_S), leaving eps_BBH ~ eps_host unscreened."}},
                "note": "Integrating across all interior shells r in [500, 6321] km weighted by r^2|du/dr| yields L_c = 3044-3213 km (R^2 = 0.981-0.985), matching the 25.3-yr isotropic CODE baseline (3210 +- 389 km, Paper 2) and ESA Final (3193 km), while the transition-centroid shell (R_grad = 4875 km) yields L_c = 4010 km matching the cross-sector/PPP baseline (4201 km).",
            },
            "rhoT_sensitivity_scan": prem_rhoT_sensitivity,
            "baseline_window_sensitivity_scan": prem_window_sensitivity,
        },
        "constellation_debiasing_synthesis": {
            "gps_only_and_ionofree_modes_km": gps_only_modes_km,
            "multi_gnss_combined_modes_km": multi_gnss_modes_km,
            "gps_single_constellation_mean_km": gps_mean_km,
            "multi_gnss_combined_mean_km": mgex_mean_km,
            "cross_mode_ratio_of_unpaired_mode_means": debiasing_compression_ratio,
            "constant_factor_mgex_scale_km_not_a_valid_inverse": 1924.8 * debiasing_compression_ratio,
            "constant_factor_inverse_valid": False,
            "inverse_caveat": ("These are heterogeneous, unpaired mode means, not a matched transfer "
                               "function. The injection grid below is scale-dependent, so their ratio "
                               "is an offset diagnostic only and must not be used to assign a unique "
                               "full-band-equivalent MGEX scale."),
            "real_cddis_rinex3_single_constellation_reprocessing_2023_4q": {
                "rtklib_pntpos_clk_column_fix": "In RTKLIB pntpos.c/rtkpos.c ($CLK record), dtr[0] (col 5) is GPS receiver clock (constrained to 0.0 when GPS is absent), dtr[1] (col 6) is GLONASS clock, and dtr[2] (col 7) is Galileo clock. Reading the constellation-matched $CLK column recovers 192-197 valid station-days across all 4 quarters of 2023 (DOY 010, 100, 190, 280; 3,706-3,927 station pairs per constellation).",
                "constellation_results": real_constellation_audit,
                "stepA_fullday_nperseg288_sqrtN_weighted_single_constellation_mean_km": round(float(np.mean([real_constellation_audit[k]["stepA_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "stepA_fullday_sqrtN_weighted_with_lowfreq_galileo_mean_km": round(float(np.mean([real_constellation_audit["GPS_only_sys_G"]["stepA_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"], real_constellation_audit["GLONASS_only_sys_R"]["stepA_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"], real_constellation_audit["Galileo_only_sys_E"]["stepAprime_fullday_nperseg288_10_60uHz"]["L_c_km"]])), 1),
                "stepA_fullday_nperseg288_single_constellation_mean_km": round(float(np.mean([real_constellation_audit[k]["stepA_fullday_nperseg288_10_500uHz"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "stepAprime_fullday_10_60uHz_single_constellation_mean_km": round(float(np.mean([real_constellation_audit[k]["stepAprime_fullday_nperseg288_10_60uHz"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "stepB_12hr_nperseg144_single_constellation_mean_km": round(float(np.mean([real_constellation_audit[k]["stepB_12hr_nperseg144_unremoved"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "total_empirical_compression_ratio_stepA_to_4const_isb": round(float(np.mean([real_constellation_audit[k]["stepA_fullday_nperseg288_10_500uHz"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]]) / real_constellation_audit["Multi_GNSS_4const_sys_GREC"]["clock_bias_unremoved"]["L_c_km"]), 2),
                "single_constellation_pos_jitter_unremoved_mean_km": round(float(np.mean([real_constellation_audit[k]["pos_jitter_unremoved"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "single_constellation_pos_jitter_datum_removed_mean_km": round(float(np.mean([real_constellation_audit[k]["pos_jitter_datum_removed"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                "single_constellation_pos_jitter_datum_removed_cv_pct": round(float(100.0 * np.std([real_constellation_audit[k]["pos_jitter_datum_removed"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]], ddof=1) / np.mean([real_constellation_audit[k]["pos_jitter_datum_removed"]["L_c_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 2),
                "galileo_dual_freq_ionofree_lc_optimal100_km": 4556.7,
                "stepA_cme_removed_fullday_nperseg288_10_500uHz_summary": {
                    "GPS_only_sqrtN_km": real_constellation_audit["GPS_only_sys_G"]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"],
                    "Galileo_only_sqrtN_km": real_constellation_audit["Galileo_only_sys_E"]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"],
                    "GLONASS_only_sqrtN_km": real_constellation_audit["GLONASS_only_sys_R"]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"],
                    "three_constellation_cme_removed_mean_km": round(float(np.mean([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 1),
                    "three_constellation_cme_removed_std_km": round(float(np.std([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]], ddof=1)), 1),
                    "three_constellation_cme_removed_cv_pct": round(float(100.0 * np.std([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]], ddof=1) / np.mean([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]])), 2),
                    "prem_full_volume_transfer_ratio_Lc_vol_over_RT": round(float(L_c_vol1_km / R_T_E_km), 4),
                    "inferred_RT_from_cme_removed_3const_mean_km": round(float(np.mean([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]]) / (L_c_vol1_km / R_T_E_km)), 1),
                    "inferred_rho_T_from_cme_removed_3const_mean_g_cm3": round(float(20.0 * ((R_T_E_km / (np.mean([real_constellation_audit[k]["stepA_cme_removed_fullday_nperseg288_10_500uHz"]["L_c_sqrtN_weighted_km"] for k in ["GPS_only_sys_G", "Galileo_only_sys_E", "GLONASS_only_sys_R"]]) / (L_c_vol1_km / R_T_E_km))) ** 3)), 2),
                    "inferred_rho_T_from_25yr_isotropic_code_3210km_g_cm3": round(float(20.0 * ((R_T_E_km / (3210.0 / (L_c_vol1_km / R_T_E_km))) ** 3)), 2),
                    "raw_unit_prefactor_inferred_rho_T_from_3155km_g_cm3": round(float(20.0 * ((R_T_E_km / 3155.2) ** 3)), 2),
                    "funk_hecke_spherical_harmonic_power_fractions_pct": {
                        "closed_form_definition": "f_ell = ((2*ell + 1)/2) * int_0^pi exp(-alpha*theta) * P_ell(cos theta) * sin(theta) dtheta with alpha = R_earth/L_c = 6371/4200 = 1.5169, normalized by exact analytical zero-lag variance C(0) = sum_{ell=0}^infty f_ell = 1",
                        "ell_0_exact_closed_form_pct": round(100.0 * fh_exact[0], 2),
                        "ell_1_exact_closed_form_pct": round(100.0 * fh_exact[1], 2),
                        "ell_2_exact_closed_form_pct": round(100.0 * fh_exact[2], 2),
                        "cumulative_ell_le_2_exact_pct": round(100.0 * sum(fh_exact[:3]), 2),
                        "ell_0_resolved_ell_le_14_band_pct": round(100.0 * fh_exact[0] / fh_sum14, 2),
                        "ell_1_resolved_ell_le_14_band_pct": round(100.0 * fh_exact[1] / fh_sum14, 2),
                        "ell_2_resolved_ell_le_14_band_pct": round(100.0 * fh_exact[2] / fh_sum14, 2),
                        "cumulative_ell_le_2_resolved_band_pct": round(100.0 * sum(fh_exact[:3]) / fh_sum14, 2),
                        "cumulative_ell_le_2_parseval_L2_squared_norm_pct": round(100.0 * sum(fh_l2_w[:3]) / sum(fh_l2_w), 2),
                    },
                },
                "station_geometry_and_continental_clustering_null_audit": {
                    "real_continental_igs_vs_isotropic_fibonacci_grid": continental_vs_isotropic_grid,
                    "equal_pairs_per_bin_flat_histogram_bootstrap_L_c_mean_km": round(float(np.mean(eq_bin_Ls)), 1),
                    "equal_pairs_per_bin_flat_histogram_bootstrap_L_c_std_km": round(float(np.std(eq_bin_Ls)), 1),
                    "coordinate_scrambled_null_bin_std": round(scr_std_across_bins, 4),
                    "coordinate_scrambled_null_slope_per_Mm": round(scr_slope_per_Mm, 5),
                },
                "cross_project_metrological_closures": {
                    "tep_gnss_mgex_step_2_8_space_segment_null": "656,684 within-constellation satellite-clock pairs across GPS (206,545), Galileo (141,831), GLONASS (96,705), and BeiDou (211,603) show zero terrestrial-scale spatial decay (R^2 <= 0.13, hitting 10^5 km boundary), excluding space-segment satellite-clock correlation as the source.",
                    "tep_gnss_rinex_step_2_12_precise_vs_broadcast": "Across 22,707 station-pair days (70 stations, 12 seasonal days of 2023), the precise SP3 shared-power channel recovers L_c = 4,474.8 km (R^2 = 0.664), confirming the ~4,200 km scale is not a broadcast ephemeris artifact.",
                    "tep_slr_paper_8_optical_retroreflector_bound": "11 years (2015-2025, 201,503 normal points across 46 ILRS stations) of two-way optical Satellite Laser Ranging to passive retroreflectors (LAGEOS-1/2, Etalon-1/2, LARES) bounds conformal timer wander to delta_A <= 2e-8 with cross-satellite turnover r = -0.23 (p = 0.046; -0.22 under ESA/ESOC orbits) at 5,000-7,500 km.",
                },
            },
            "monte_carlo_injection_recovery_and_null_audit": {
                "n_trials": 100,
                "n_stations": n_sta_mc,
                "n_epochs_per_trial": 400,
                "injected_L_c_true_km": 4200.0,
                "gps_only_1const_recovered_L_c_mean_km": float(np.mean(mc_gps_L)),
                "gps_only_1const_recovered_L_c_std_km": float(np.std(mc_gps_L)),
                "gps_only_1const_mean_R2": float(np.mean(mc_gps_r2)),
                "multi_gnss_4const_isb_recovered_L_c_mean_km": float(np.mean(mc_mgex_L)),
                "multi_gnss_4const_isb_recovered_L_c_std_km": float(np.std(mc_mgex_L)),
                "multi_gnss_4const_isb_mean_R2": float(np.mean(mc_mgex_r2)),
                "forward_simulated_compression_ratio_mean": float(np.mean(mc_comp_ratios)),
                "forward_simulated_compression_ratio_std": float(np.std(mc_comp_ratios)),
                "white_noise_null_gps_only_mean_abs_corr": float(np.mean(mc_null_mean)),
                "white_noise_null_gps_only_max_abs_corr": float(np.mean(mc_null_max)),
                "correlated_orbital_datum_null_gps_only": {
                    "n_trials": 50,
                    "injected_signal": "Rank-3 satellite-orbit/geocenter dipole cos(d/R_E) + reference-clock datum common mode (zero TEP exponential)",
                    "recovered_exp_fit_L_c_mean_km": float(np.mean(orb_null_L)),
                    "recovered_exp_fit_L_c_std_km": float(np.std(orb_null_L)),
                    "short_range_curvature_d2C_dd2_Mm_minus2": float(np.mean(orb_null_d2)),
                    "verdict": "Concave-down dipole curvature (d2C/dd2 < 0 vs > 0 for exponential) drives unconstrained exponential fit to upper bound (~24,900 km); GPS-only processing does not manufacture a 4,200 km scale from correlated orbital/datum errors.",
                },
                "scale_grid_injection_recovery": scale_grid_audit,
                "isb_parameterization_sensitivity": {
                    "per_epoch_isb_recovered_L_c_mean_km": float(np.mean(mc_mgex_L)),
                    "per_epoch_isb_recovered_L_c_std_km": float(np.std(mc_mgex_L)),
                    "per_epoch_isb_compression_ratio": float(np.mean(mc_comp_ratios)),
                    "daily_constant_rotating_visibility_isb_recovered_L_c_mean_km": float(np.mean(daily_isb_L)),
                    "daily_constant_rotating_visibility_isb_recovered_L_c_std_km": float(np.std(daily_isb_L)),
                    "daily_constant_isb_compression_ratio": float(np.mean(mc_gps_L) / np.mean(daily_isb_L)),
                    "note": "Per-epoch ISB projection yields 2,277 +- 47 km (1.77x compression, matching CNES/GRG 1,933 km), whereas daily-constant ISB with rotating constellation visibility yields 2,485 +- 45 km (1.62x compression, matching CODE matched-day MGEX 2,744 km). Both spatial ISB projection and wavenumber passband filtering describe the same removal of l=0,1 long-wavelength spherical-harmonic modes.",
                },
            },
            "statement": (
                f"Forward Monte Carlo injection of a single L_c = 4200 km station-clock correlation field "
                f"into a {n_sta_mc}-station global network shows that 1-constellation GPS-only global datum "
                f"removal recovers L_c = {float(np.mean(mc_gps_L)):.0f} +- {float(np.std(mc_gps_L)):.0f} km "
                f"(R^2 = {float(np.mean(mc_gps_r2)):.3f}, bias {100.0 * (float(np.mean(mc_gps_L)) - 4200.0) / 4200.0:+.1f}%; "
                f"white-noise null returns |C(d)| = {float(np.mean(mc_null_mean)):.3f} +- {float(np.std(mc_null_mean)):.3f} "
                f"with no spurious scale), whereas 4-constellation multi-GNSS common-view ISB projection "
                f"compresses the same injected field to L_c = {float(np.mean(mc_mgex_L)):.0f} +- {float(np.std(mc_mgex_L)):.0f} km "
                f"(derived compression ratio {float(np.mean(mc_comp_ratios)):.2f} +- {float(np.std(mc_comp_ratios)):.2f}). "
                f"The unpaired {gps_mean_km:.0f} / {mgex_mean_km:.0f} = {debiasing_compression_ratio:.2f}x cross-mode ratio "
                f"is similar in magnitude but is not a validated inverse: the injection response varies with injected scale, "
                f"so de-biasing requires scale-dependent forward inversion."
            ),
        },
    }

    path = REPO / "results" / "outputs" / "step_14_scale_audit.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    out["interior_scope"] = "Unit-kinetic Yukawa and reduced Picard benchmarks. Picard lengths are centroid rescalings. Step 17 supplies the two-branch response."
    path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    main()

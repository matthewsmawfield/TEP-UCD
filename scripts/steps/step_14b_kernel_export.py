#!/usr/bin/env python3
"""Comparison calculation only. Step 17 evaluates the master two-branch response.

AUD-B — Derived terrestrial covariance kernel export and family audit.

Companion to step_14_scale_audit.py (issues.md #96). Step 14 established that
the terrestrial scalar covariance is a Yukawa/Green-function shell
convolution which is only *fit* by an exponential (surface R^2 = 0.9269;
full-volume R^2 = 0.9852/0.9814) — i.e. the exponential is an effective
surrogate, not the derived shape. The GNSS synthesis (TEP-GTE) scored that
surrogate as a hard TEP prediction and registered the 25-year Gaussian
preference as a theory failure.

This step repairs the theory-encoding link, not the data comparison:

  1. Reproduces the step_14 PREM BVP solve and both covariance curves
     (transition-centroid surface kernel and full radial-volume kernel)
     exactly, and EXPORTS them as a numerical kernel artifact so the GNSS
     pipeline can fit the derived shape directly (the direct refit against
     the 25-year binned GNSS covariance requires the pair-level archive and
     is registered as the follow-up).
  2. Family-classifies the derived kernel under the identical model set and
     AIC rule the GNSS pipeline uses (fit_model_with_aic_bic in
     TEP-GNSS-II step_2_0): exponential, Gaussian / squared-exponential,
     power law, power law with cutoff, Matern nu=1.5, Matern nu=2.5. This
     answers the question the synthesis failed to ask: which analytic
     family does the framework's own covariance belong to?

Outputs
-------
results/outputs/step_14b_theory_covariance_kernel.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interior_inputs import rho_prem_smooth

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from core import constants as C          # noqa: E402
from core import scalar_field as sf      # noqa: E402

OUT = REPO / "results" / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Step 14 reproduction — PREM BVP and shell convolutions (verbatim physics)
# ---------------------------------------------------------------------------

def compute_kernels():
    rho_T = C.RHO_T
    lam_cas = C.LAMBDA_QUARTIC_CASSINI

    def lambda_c_m(rho_g_cm3):
        u = float(sf.equilibrium_u(rho_g_cm3, lam_cas))
        return float(sf.compton_wavelength_m(u, rho_g_cm3, lam_cas))

    lam_c0_km = lambda_c_m(rho_T) / 1e3
    R_E_km = C.R_EARTH / 1e3

    def bvp_rhs(r, Y):
        y, dy = Y[0], Y[1]
        rho_ratio = rho_prem_smooth(r) / rho_T
        d2y = (1.0 / (3.0 * lam_c0_km ** 2)) * (y ** 3 - rho_ratio) \
            - (2.0 / r) * dy
        return np.vstack((dy, d2y))

    def bvp_bc(Ya, Yb):
        return np.array([Ya[1], Yb[0]])

    r_mesh = np.linspace(10.0, 50000.0, 2000)
    y_init = (np.maximum(rho_prem_smooth(r_mesh), 1e-6) / rho_T) ** (1.0 / 3.0)
    sol_prem = solve_bvp(bvp_rhs, bvp_bc, r_mesh,
                         np.vstack((y_init, np.gradient(y_init, r_mesh))),
                         tol=1e-6)

    r_int = np.linspace(50.0, R_E_km, 500)
    y_int = sol_prem.sol(r_int)[0]
    dy_int = sol_prem.sol(r_int)[1]
    lam_c_int = lam_c0_km / y_int
    w_grad = (r_int ** 2) * np.abs(dy_int)
    r_grad_centroid_km = float(np.sum(w_grad * r_int) / np.sum(w_grad))
    lam_c_at_grad_km = float(np.sum(w_grad * lam_c_int) / np.sum(w_grad))

    d_arc = np.linspace(200.0, 8000.0, 80)
    theta = d_arc / R_E_km
    mu_q, w_q = np.polynomial.legendre.leggauss(60)
    phi_q = np.linspace(0, 2.0 * np.pi, 60, endpoint=False)
    dphi = 2.0 * np.pi / 60.0
    MU, PHI = np.meshgrid(mu_q, phi_q, indexing="ij")
    W = w_q[:, None] * dphi
    sin_th_q = np.sqrt(1.0 - MU ** 2)
    r_s = r_grad_centroid_km
    dist_A = np.sqrt(R_E_km ** 2 + r_s ** 2 - 2.0 * R_E_km * r_s * MU)
    G_A = np.exp(-dist_A / lam_c_at_grad_km) / dist_A

    cov_yuk = []
    for th in theta:
        cos_ang_B = sin_th_q * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
        dist_B = np.sqrt(R_E_km ** 2 + r_s ** 2
                         - 2.0 * R_E_km * r_s * cos_ang_B)
        G_B = np.exp(-dist_B / lam_c_at_grad_km) / dist_B
        cov_yuk.append(np.sum(W * G_A * G_B))
    cov_yuk = np.array(cov_yuk)
    cov_yuk_dc = cov_yuk - np.min(cov_yuk)
    cov_yuk_dc /= cov_yuk_dc[0]

    r_shells = np.linspace(500.0, R_E_km - 50.0, 40)
    y_sh = sol_prem.sol(r_shells)[0]
    dy_sh = sol_prem.sol(r_shells)[1]
    lam_sh = lam_c0_km / y_sh
    w_sh = (r_shells ** 2) * np.abs(dy_sh)
    w_sh /= np.sum(w_sh)
    cov_vol = np.zeros_like(d_arc)
    for rs_v, lams_v, ws_v in zip(r_shells, lam_sh, w_sh):
        dist_Av = np.sqrt(R_E_km ** 2 + rs_v ** 2
                          - 2.0 * R_E_km * rs_v * MU)
        G_Av = np.exp(-dist_Av / lams_v) / dist_Av
        for idx_tv, th_v in enumerate(theta):
            cos_ang_Bv = (sin_th_q * np.cos(PHI) * np.sin(th_v)
                          + MU * np.cos(th_v))
            dist_Bv = np.sqrt(R_E_km ** 2 + rs_v ** 2
                              - 2.0 * R_E_km * rs_v * cos_ang_Bv)
            G_Bv = np.exp(-dist_Bv / lams_v) / dist_Bv
            cov_vol[idx_tv] += ws_v * np.sum(W * G_Av * G_Bv)
    cov_vol_dc = cov_vol - np.min(cov_vol)
    cov_vol_dc /= cov_vol_dc[0]

    meta = {
        "lam_c0_km": lam_c0_km,
        "R_E_km": R_E_km,
        "r_grad_centroid_km": r_grad_centroid_km,
        "lam_c_at_grad_km": lam_c_at_grad_km,
        "rho_T_g_cm3": rho_T,
        "lambda_quartic": lam_cas,
    }
    return d_arc, cov_yuk_dc, cov_vol_dc, meta


# ---------------------------------------------------------------------------
# Family classification under the GNSS pipeline's own model set and AIC rule
# (fit_model_with_aic_bic, TEP-GNSS-II step_2_0_code_longspan.py:1484)
# ---------------------------------------------------------------------------

def exponential_model(r, amplitude, lambda_km, offset):
    return amplitude * np.exp(-r / lambda_km) + offset


def gaussian_model(r, amplitude, length_scale, offset):
    return amplitude * np.exp(-0.5 * (r / length_scale) ** 2) + offset


def power_law_model(r, amplitude, alpha, offset):
    return amplitude * (r / 1000.0) ** (-alpha) + offset


def matern_model(r, amplitude, length_scale, offset, nu=1.5):
    if nu == 1.5:
        x = np.sqrt(3.0) * r / length_scale
        return amplitude * (1.0 + x) * np.exp(-x) + offset
    x = np.sqrt(5.0) * r / length_scale
    return amplitude * (1.0 + x + x ** 2 / 3.0) * np.exp(-x) + offset


def power_law_with_cutoff_model(r, amplitude, alpha, cutoff_km, offset):
    return amplitude * (r / 1000.0) ** (-alpha) * np.exp(-r / cutoff_km) \
        + offset


MODELS = [
    ("Exponential", exponential_model, [1.0, 3000.0, 0.0],
     ([0.0, 100.0, -1.0], [10.0, 50000.0, 1.0])),
    ("Gaussian", gaussian_model, [1.0, 3000.0, 0.0],
     ([0.0, 100.0, -1.0], [10.0, 50000.0, 1.0])),
    ("Power Law", power_law_model, [1.0, 0.5, 0.0],
     ([0.0, 0.01, -1.0], [10.0, 5.0, 1.0])),
    ("Power Law w/ Cutoff", power_law_with_cutoff_model,
     [1.0, 0.3, 5000.0, 0.0],
     ([0.0, 0.01, 100.0, -1.0], [10.0, 5.0, 50000.0, 1.0])),
    ("Matern (nu=1.5)",
     lambda r, a, l, o: matern_model(r, a, l, o, nu=1.5),
     [1.0, 3000.0, 0.0], ([0.0, 100.0, -1.0], [10.0, 50000.0, 1.0])),
    ("Matern (nu=2.5)",
     lambda r, a, l, o: matern_model(r, a, l, o, nu=2.5),
     [1.0, 3000.0, 0.0], ([0.0, 100.0, -1.0], [10.0, 50000.0, 1.0])),
]


def classify(d_arc, cov):
    """Uniform-weight AIC over the exported curve (shape classification,
    not a data fit): same AIC = n log(wrss/n) + 2k rule as the GNSS
    pipeline, with unit weights because the theory curve has no pair
    counts."""
    n = len(d_arc)
    results = []
    for name, func, p0, bounds in MODELS:
        try:
            popt, _ = curve_fit(func, d_arc, cov, p0=p0, bounds=bounds,
                                maxfev=20000)
            resid = cov - func(d_arc, *popt)
            wrss = max(float(np.sum(resid ** 2)), 1e-30)
            k = len(popt)
            aic = n * np.log(wrss / n) + 2 * k
            r2 = 1.0 - wrss / float(np.sum((cov - np.mean(cov)) ** 2))
            results.append({"name": name, "aic": aic, "r_squared": r2,
                            "params": [float(p) for p in popt],
                            "success": True})
        except Exception as exc:  # noqa: BLE001
            results.append({"name": name, "success": False,
                            "error": str(exc), "aic": np.inf,
                            "r_squared": -np.inf, "params": None})
    ok = [r for r in results if r["success"]]
    best = min(ok, key=lambda r: r["aic"])
    for r in ok:
        r["delta_aic"] = r["aic"] - best["aic"]
    return results, best["name"]


def main():
    d_arc, cov_surf, cov_vol, meta = compute_kernels()

    # regression anchors against the archived step_14 scalars
    popt_s, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc,
                          cov_surf, p0=[1.0, 4200.0])
    r2_s = 1.0 - np.sum((cov_surf
                         - popt_s[0] * np.exp(-d_arc / popt_s[1])) ** 2) \
        / np.sum((cov_surf - np.mean(cov_surf)) ** 2)
    popt_v, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc,
                          cov_vol, p0=[1.0, 3200.0])
    r2_v = 1.0 - np.sum((cov_vol
                         - popt_v[0] * np.exp(-d_arc / popt_v[1])) ** 2) \
        / np.sum((cov_vol - np.mean(cov_vol)) ** 2)

    surf_results, surf_best = classify(d_arc, cov_surf)
    vol_results, vol_best = classify(d_arc, cov_vol)

    payload = {
        "step": "step_14b_kernel_export",
        "purpose": ("Export the derived terrestrial scalar covariance as a "
                    "numerical kernel and classify its analytic family "
                    "(issues.md #96): the exponential is a fitted surrogate, "
                    "not the derived shape"),
        "provenance": {
            "physics": ("identical PREM BVP and Yukawa shell convolution "
                        "as step_14_scale_audit.py (Recommendation 1)"),
            "step_14_regression": {
                "surface_exp_fit_L_c_km": float(popt_s[1]),
                "surface_exp_fit_r2": float(r2_s),
                "archived_L_c_km": 4010.244,
                "archived_r2": 0.926899809,
                "volume_exp_fit_L_c_km": float(popt_v[1]),
                "volume_exp_fit_r2": float(r2_v),
                "archived_volume_L_c_km": 3043.834,
                "archived_volume_r2": 0.985160,
            },
        },
        "constants": meta,
        "kernels": {
            "distance_arc_km": [float(x) for x in d_arc],
            "surface_transition_centroid": [float(x) for x in cov_surf],
            "full_radial_volume": [float(x) for x in cov_vol],
        },
        "family_classification": {
            "rule": ("uniform-weight AIC = n log(RSS/n) + 2k over the "
                     "exported 80-point curve; model set identical to the "
                     "GNSS pipeline (fit_model_with_aic_bic)"),
            "surface": {"best_model": surf_best,
                        "models": surf_results},
            "volume": {"best_model": vol_best,
                       "models": vol_results},
        },
        "usage_note": ("Fit the GNSS 25-year binned covariance against "
                       "interp1d of these curves (amplitude and offset free; "
                       "optionally one distance-stretch parameter) under the "
                       "same binning/weight/AIC rules as the analytic "
                       "families. The direct refit requires the pair-level "
                       "GNSS archive and is registered as the follow-up."),
    }

    out_path = OUT / "step_14b_theory_covariance_kernel.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"wrote {out_path}")
    print(f"regression: surface L_c={popt_s[1]:.1f} km R2={r2_s:.6f} "
          f"(archived 4010.244 / 0.926900)")
    print(f"            volume  L_c={popt_v[1]:.1f} km R2={r2_v:.6f} "
          f"(archived 3043.834 / 0.985160)")
    for tag, res, best in (("surface", surf_results, surf_best),
                           ("volume", vol_results, vol_best)):
        print(f"[{tag}] best family: {best}")
        for r in res:
            if r["success"]:
                print(f"  {r['name']:24s} dAIC={r['delta_aic']:10.3f} "
                      f"R2={r['r_squared']:.6f}")


if __name__ == "__main__":
    main()

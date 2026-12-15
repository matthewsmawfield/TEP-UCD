"""Shared density inputs for the benchmark and two-branch calculations."""
import numpy as np
from scipy.integrate import solve_ivp

def rho_prem_smooth(r_km):
    s1 = 0.5 * (1.0 - np.tanh((r_km - 1221.5) / 30.0))
    s2 = 0.5 * (1.0 + np.tanh((r_km - 1221.5) / 30.0)) * 0.5 * (1.0 - np.tanh((r_km - 3480.0) / 30.0))
    s3 = 0.5 * (1.0 + np.tanh((r_km - 3480.0) / 30.0)) * 0.5 * (1.0 - np.tanh((r_km - 5701.0) / 30.0))
    s4 = 0.5 * (1.0 + np.tanh((r_km - 5701.0) / 30.0)) * 0.5 * (1.0 - np.tanh((r_km - 6371.0) / 30.0))
    return 1.0005 * (12.90 * s1 + 11.05 * s2 + 4.90 * s3 + 3.55 * s4)

def lane_emden_density(n_eff, R_km, M_kg, N=4000):
    """Return rho(r) [g/cm^3] on an N-point radius grid [km] for a polytrope
    of index n_eff normalized to total mass M_kg within radius R_km."""
    def rhs(xi, y):
        th, dth = y
        return [dth, 0.0 if th <= 0 else -(th ** n_eff) - (2.0 / xi) * dth]
    def ev(xi, y):
        return y[0]
    ev.terminal = True
    ev.direction = -1
    xi0 = 1e-5
    sol = solve_ivp(rhs, [xi0, 30.0], [1.0 - xi0**2 / 6.0, -xi0 / 3.0],
                    events=ev, max_step=0.01, rtol=1e-10, atol=1e-12)
    xi1 = float(sol.t[-1])
    r = np.linspace(0.0, R_km, N)
    x = np.clip(r / R_km * xi1, xi0, xi1 * 0.999999)
    th = np.interp(x, sol.t, np.maximum(sol.y[0], 0.0))
    rho_prof = th ** n_eff
    rho_prof[x > sol.t[-1]] = 0.0
    # normalize so 4 pi int rho r^2 dr = M
    m_int = 4.0 * np.pi * np.trapezoid(rho_prof * (r * 1e3) ** 2, r * 1e3)
    rho_c = M_kg / m_int  # kg/m^3
    return r, rho_prof * rho_c / 1e3  # g/cm^3


raw_planets = [
    # (name, M_kg, R_vol_km, R_eq_km, n_eff, k_moi, extra_marks_frac)
    ("Saturn",          5.6834e26, 58232.0, 60268.0, 1.375, 0.2181, {"diffuse_core_outer_0.6R": 0.6, "wind_decay_base_0.825R": 0.825}),
    ("Jupiter",         1.89813e27,69911.0, 71492.0, 0.979, 0.26393,{"dilute_core_0.45R": 0.45, "wind_decay_base_0.95R": 0.95}),
    ("Uranus",          8.6810e25, 25362.0, 25559.0, 1.313, 0.225,  {}),
    ("Neptune",         1.02413e26,24622.0, 24764.0, 1.181, 0.240,  {}),
    ("Earth_polytrope", 5.9722e24,  6371.0,  6378.1, 0.465, 0.3307, {}),
    ("Venus",           4.8673e24,  6051.8,  6051.8, 0.470, 0.330,  {}),
    ("Mercury",         3.3011e23,  2439.7,  2439.7, 0.357, 0.346,  {}),
]

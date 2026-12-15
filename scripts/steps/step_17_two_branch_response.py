"""Static two-branch response, using the sibling A0 finite-volume implementation.

The shell and volume controls use Step 14's source weights. Independent,
angularly white sources are a conditional example, not a measured excitation
spectrum. No GNSS lengths enter the background, Green function or fit.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import solveh_banded
from scipy.optimize import curve_fit
from scipy.special import eval_legendre

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT.parent / "TEP/scripts/steps"))
from interior_inputs import lane_emden_density, raw_planets, rho_prem_smooth
import step_53_unified_profile as p
from step_90_two_zone_secular_drift_closure import GALACTIC_FLOOR, AMBIENT_DENSITY, LAMBDA_CASSINI

LAM = p.LAM_M2 * LAMBDA_CASSINI / p.LAMBDA
D = np.linspace(200., 8000., 80)


def background(mass, radius, density, n, outer, floor=GALACTIC_FLOOR, lam=LAM):
    factor = np.exp(-floor)
    amb = AMBIENT_DENSITY * factor

    def rho(r):
        return factor * density(r / 1000) + amb

    r, u, _, res, _ = p.solve_body(mass, radius, rho, amb, p.u_eq(amb, lam),
                                    n=n, r_out_fac=outer, lam_m2=lam)
    grad = abs(np.gradient(u, r))
    x = np.linspace(50., radius / 1000, 500)
    w = x**2 * np.interp(x*1000, r, grad)
    # Report both the original equal-sample estimator and a continuous integral.
    y = np.linspace(0., radius, 4001)
    wy = y**2 * np.interp(y, r, grad)
    result = dict(outer_radii=outer, nodes=n, baseline=floor, residual=res,
                  central_over_equilibrium=u[0]/p.u_eq(rho(0.), lam),
                  center_minus_surface=u[0]-np.interp(radius, r, u),
                  centroid_step14_km=np.average(x, weights=w),
                  centroid_integral_km=np.trapezoid(y*wy, y)/np.trapezoid(wy, y)/1000)
    return result, (r, u, p.rho_to_m2(rho(r)), p.rho_to_m2(amb), lam)


def project(data, centroid, lmax, shells=40, radius=p.REARTH):
    arc = D * (radius/p.REARTH)
    r, u, rho, amb, lam = data
    _, diag, conduct, _, _ = p._radial_balance(r, u, rho, amb, lam)
    faces = (r[1:]+r[:-1])/2
    widths = np.diff(np.r_[0., faces])
    volumes = np.diff(np.r_[0., faces**3])/3
    grad = np.gradient(u, r)
    kt = p.P_X(grad[:-1])
    # Solve J_l g_l = surface interpolation vector. Symmetry gives the
    # surface response to any unit integrated radial source by reciprocity.
    j = np.searchsorted(r, radius)
    obs = np.zeros_like(diag)
    obs[j] = (radius-r[j-1])/(r[j]-r[j-1])
    obs[j-1] = 1-obs[j]
    rs = np.linspace(500e3, p.REARTH-50e3, shells) * (radius/p.REARTH)
    weights = rs**2 * np.interp(rs, r, abs(grad))
    if shells != 40:
        weights[[0,-1]] *= .5  # trapezoidal refinement of legacy equal samples
    weights /= sum(weights)
    src = volumes * (rho[:-1]-amb) * np.exp(-u[:-1])
    power, response = [], {}
    for ell in range(1, lmax+1):  # remove the uniform datum exactly
        band = np.array([diag + ell*(ell+1)*kt*widths, np.r_[-conduct[:-1], 0.]])
        g = solveh_banded(band, obs, lower=True)
        if ell <= 4:
            response[str(ell)] = float(g @ src)
            direct = obs @ solveh_banded(band, src, lower=True)
            if not np.isclose(response[str(ell)], direct, rtol=1e-9, atol=0):
                raise ArithmeticError("Surface adjoint disagrees with direct density solve")
        power.append((2*ell+1)*np.array([
            np.interp(centroid*1000, r[:-1], g)**2,
            weights @ (np.interp(rs, r[:-1], g)**2)]))
    power = np.array(power)
    ell = np.arange(1, lmax+1)
    basis = eval_legendre(ell[:, None], np.cos(arc*1000/radius))
    out = dict(lmax=lmax, shells=shells, surface_du_per_unit_fractional_density_Pell=response)
    for name, spectrum in zip(('shell','volume'), power.T):
        cov = spectrum @ basis / spectrum.sum()
        shape = (cov-cov.min())/(cov[0]-cov.min())
        def model(d, a, length):
            return a*np.exp(-d/length)
        fit, _ = curve_fit(model, arc, shape, p0=[1., 3000.], bounds=(0., np.inf))
        higher = spectrum[1:] @ basis[1:] / spectrum[1:].sum()
        higher -= higher.min()
        higher /= higher[0]
        no_dipole, _ = curve_fit(model, arc, higher, p0=[1.,3000.], bounds=(0., np.inf))
        # C(0) is known analytically from the multipole sum. Its first
        # 1/e crossing is independent of the window subtraction and fit.
        idx = np.flatnonzero(cov < np.exp(-1))
        crossing = None
        if len(idx) and idx[0] > 0:
            ii = idx[0]
            crossing = np.interp(np.exp(-1), cov[ii-1:ii+1][::-1], arc[ii-1:ii+1][::-1])
        out[name] = dict(raw_first_e_fold_km=crossing, multipole_variance_fraction=(spectrum/spectrum.sum()).tolist(),
                         without_dipole_exponential_km=no_dipole[1], correlation_over_zero=cov.tolist(), step14_shape=shape.tolist(),
                         exponential_km=fit[1], r2=1-np.sum((shape-model(arc,*fit))**2)/np.sum((shape-shape.mean())**2),
                         dipole_power_fraction=spectrum[0]/spectrum.sum())
    return out


def main():
    p.OPERATOR = 'two_branch'
    out = dict(operator='Step 53 two_branch, relative excursion, static spherical, B=0',
               lambda_quartic=LAMBDA_CASSINI, arc_km=D.tolist(),
               scope='Angularly white independent shells, Step 14 gradient weights. Unit fractional density derivatives. Excitation spectrum, absolute GNSS variance and moving endpoints OPEN.',
               earth=[], planets={})
    for n, outer, floor, lam, lmax, shells in [
            (4000,100,GALACTIC_FLOOR,LAM,128,40), (8000,200,GALACTIC_FLOOR,LAM,256,40),
            (16000,500,GALACTIC_FLOOR,LAM,512,40), (16000,200,GALACTIC_FLOOR,LAM,512,160),
            (16000,200,GALACTIC_FLOOR,LAM,512,640), (8000,200,0.,LAM,256,40), (8000,200,GALACTIC_FLOOR,p.LAM_M2,256,40)]:
        row, data = background(p.MEARTH,p.REARTH,rho_prem_smooth,n,outer,floor,lam)
        row['lambda_over_reference'] = lam/p.LAM_M2
        row.update(project(data, row['centroid_step14_km'], lmax, shells))
        out['earth'].append(row)
        print(n,outer,shells,row['centroid_step14_km'],row['centroid_integral_km'],
              row['shell']['exponential_km'],row['volume']['exponential_km'],row['surface_du_per_unit_fractional_density_Pell'])
    # Same mass and radius, uniform interior. Test shape specificity.
    mean = p.MEARTH / (4*np.pi*p.REARTH**3/3) / 1000
    row, data = background(p.MEARTH, p.REARTH, lambda x: mean*(np.asarray(x)<=p.REARTH/1000),
                           8000, 200)
    row.update(project(data, row['centroid_step14_km'], 256, 40))
    out['uniform_sphere'] = row
    for name, mass, radius, _, index, _, marks in raw_planets:
        grid, dens = lane_emden_density(index, radius, mass, N=6000)
        def density(x):
            return np.interp(x, grid, dens, right=0.)
        row, (r,u,*_) = background(mass,radius*1000,density,8000,200)
        row['depth_minus_surface'] = {key:np.interp(frac*radius*1000,r,u)-np.interp(radius*1000,r,u)
                                      for key, frac in marks.items()}
        out['planets'][name] = row
    ref, refined = out['earth'][1], out['earth'][4]
    checks = {
        'finite_volume_residual': all(x['residual'] < 1e-9 for x in
            [*out['earth'], *out['planets'].values(), out['uniform_sphere']]),
        'uniform_deep_kinetic_limit': abs(out['uniform_sphere']['centroid_integral_km']/(p.REARTH/1000)-10/13) < .001,
        'shell_refinement': abs(ref['shell']['exponential_km']-refined['shell']['exponential_km']) < 1.,
        'volume_refinement': abs(out['earth'][3]['volume']['exponential_km']-refined['volume']['exponential_km']) < 1.,
        'angular_response': all(abs(c) <= 1+1e-12 for x in out['earth']
            for k in ('volume','shell') for c in x[k]['correlation_over_zero']),
    }
    if not all(checks.values()):
        raise ArithmeticError(checks)
    out['checks'] = {k:bool(v) for k,v in checks.items()}
    files = [Path(__file__), Path(__file__).with_name('interior_inputs.py'), Path(p.__file__),
             Path(p.__file__).with_name('step_90_two_zone_secular_drift_closure.py')]
    out['sha256'] = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    path = ROOT/'results/outputs/step_17_two_branch_response.json'
    path.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    return path


if __name__ == '__main__':
    main()

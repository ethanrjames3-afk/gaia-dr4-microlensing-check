"""Sensitivity of the astrometric theta_E to the (fixed) level-2 photometric parameters,
done WITHOUT epoch photometry (the archive's EPOCH_PHOTOMETRY returned HTTP 500):
 (1) Monte Carlo over the catalogue level-2 errors (zero errors stay zero: flagged);
 (2) grid over the microlensing-parallax vector (piN, piE) in [-0.5, 0.5]^2 with tmax,u0,tE held:
     astrometric chi2 surface and theta_E range for pi_E within the astrometric 1-sigma region
     (delta chi2 < 2.3 after rescaling by chi2/dof).  This is the astrometry's own (weak) pi_E constraint.
 (3) theta_E as tE is varied +-20% and u0 x [0.5, 2] (shape uncertainty a blend fit could cause).
Run from project folder: python -I scripts/gaia_ml/epoch/sensitivity_level2.py"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits, mlcore as mc
from refit_astrometry import EVENTS, RECIPE, TREF, ast_dict, catalogue
rng = np.random.default_rng(7)
out = {}
for name, sid in EVENTS:
    r0 = catalogue(sid)
    tr, _ = L.transits_dpac(L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat"), **RECIPE)
    a = ast_dict(tr)
    p = dict(tmax=r0.paczynski2_tmax, u0=r0.paczynski2_u0, tE=r0.paczynski2_te,
             piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east)
    e = dict(tmax=r0.paczynski2_tmax_error, u0=r0.paczynski2_u0_error, tE=r0.paczynski2_te_error,
             piN=r0.paczynski2_parallax_north_error, piE=r0.paczynski2_parallax_east_error)
    base = fits.fit_ast(a, TREF, p)
    th0, s2 = base["x"][5], max(1.0, base["chi2dof"])
    ths = []
    for _ in range(500):
        q = {k: p[k] + rng.normal(0, e[k]) for k in p}
        q["tE"] = abs(q["tE"])
        ths.append(fits.fit_ast(a, TREF, q)["x"][5])
    ths = np.array(ths)
    g = np.linspace(-0.5, 0.5, 51)
    C2 = np.zeros((g.size, g.size)); TH = np.zeros_like(C2)
    for i, pn in enumerate(g):
        for j, pe in enumerate(g):
            r = fits.fit_ast(a, TREF, dict(p, piN=pn, piE=pe))
            C2[i, j] = r["chi2"]; TH[i, j] = r["x"][5]
    ib = np.unravel_index(np.argmin(C2), C2.shape)
    reg = (C2 - C2.min()) / s2 < 2.3
    shape = {}
    for ftE in (0.8, 1.2):
        shape[f"tE_x{ftE}"] = float(fits.fit_ast(a, TREF, dict(p, tE=p["tE"] * ftE))["x"][5])
    for fu in (0.5, 2.0):
        shape[f"u0_x{fu}"] = float(fits.fit_ast(a, TREF, dict(p, u0=p["u0"] * fu))["x"][5])
    o = dict(theta=float(th0),
             mc_catalogue_errors=dict(std=float(np.std(ths)), q16_84=[float(x) for x in np.percentile(ths, [16, 84])],
                                      zero_error_params=[k for k in e if e[k] < 1e-6]),
             piE_grid=dict(best_piN=float(g[ib[0]]), best_piE=float(g[ib[1]]),
                           dchi2_catalogue_vs_best=float((base["chi2"] - C2.min()) / s2),
                           theta_at_best=float(TH[ib]),
                           theta_range_in_1sigma_region=[float(TH[reg].min()), float(TH[reg].max())],
                           piE_range_in_1sigma_region=[float(np.hypot(*np.meshgrid(g, g, indexing='ij'))[reg].min()),
                                                       float(np.hypot(*np.meshgrid(g, g, indexing='ij'))[reg].max())]),
             shape=shape)
    out[name] = o
    print(name, json.dumps(o))
json.dump(out, open("results/gaia_ml/epoch/sensitivity_level2.json", "w"), indent=1)

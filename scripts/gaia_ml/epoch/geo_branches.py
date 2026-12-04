"""Photometric u0 branches in the GEOCENTRIC parametrisation (DPAC's +/-u0 degeneracy): the trajectory
uses q(t) = P(t) - P(t0) - (t - t0) dP/dt(t0) in place of P (t0 = our heliocentric best tmax), and the
geocentric u0 sign is constrained. The same q is used in the astrometric template.
Run after refit_photometry.py:  python -I scripts/gaia_ml/epoch/geo_branches.py"""
import os, sys, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits, mlcore as mc
from refit_astrometry import EVENTS, RECIPE, TREF, ast_dict, catalogue
from refit_photometry import load_lc
D = "results/gaia_ml/epoch"
ph = json.load(open(f"{D}/photometry.json")); ast = json.load(open(f"{D}/astrometry.json"))
g = pd.read_csv("data/gaia_ml/raw/ml_gaia_source.csv")
out = {}
for name, sid in EVENTS:
    r0 = catalogue(sid); gs = g[g.source_id == sid].iloc[0]
    p = ph[name]
    t, mag, s0, _ = load_lc(sid)
    sig = np.hypot(s0, p["error_floor_mag"])
    best = min((p["pspl_par_plus"], p["pspl_par_minus"]), key=lambda z: z["chi2"])
    t0 = best["tmax"]
    f = lambda x: mc.parallax_NE(x, gs.ra, gs.dec, 1.01)
    P0 = np.array(f(t0)); Pd = (np.array(f(t0 + 0.5)) - np.array(f(t0 - 0.5)))
    def q(x):
        PN, PE = f(x)
        return PN - P0[0] - (x - t0) * Pd[0], PE - P0[1] - (x - t0) * Pd[1]
    qN, qE = q(t)
    tr, _ = L.transits_dpac(L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat"), **RECIPE)
    A = ast_dict(tr)
    aN, aE = q(A["t"])
    Aq = dict(A, PN=aN, PE=aE)
    scale = ast[name]["theta_err_defended"] / ast[name]["catalogue_branch"]["theta_err"]
    s2 = max(1.0, ast[name]["catalogue_branch"]["chi2dof"])
    o = dict(t0par=float(t0))
    for sgn, br in ((1, "plus"), (-1, "minus")):
        start = dict(tmax=best["tmax"], u0=abs(best["u0"]) + 0.02, tE=best["tE"], piN=best["piN"], piE=best["piE"], m0=best["m0"])
        fr = fits.fit_phot(t, mag, sig, qN, qE, start, sgn, nstart=40, rng=np.random.default_rng(3))
        ra = fits.fit_ast(Aq, TREF, dict(tmax=fr["tmax"], u0=fr["u0"], tE=fr["tE"], piN=fr["piN"], piE=fr["piE"]))
        o[br] = dict(tmax=float(fr["tmax"]), u0_geo=float(fr["u0"]), tE=float(fr["tE"]), piN=float(fr["piN"]), piE=float(fr["piE"]),
                     piE_abs=float(np.hypot(fr["piN"], fr["piE"])), chi2_phot=float(fr["chi2"]),
                     u0_at_bound=bool(abs(fr["u0"]) < 1e-4),
                     theta=float(ra["x"][5]), theta_err_defended_scale=float(ra["err"][5] * scale), chi2_ast=float(ra["chi2"]),
                     chi2_ast_rescaled=float(ra["chi2"] / s2))
    o["dchi2_phot_minus_minus_plus"] = o["minus"]["chi2_phot"] - o["plus"]["chi2_phot"]
    o["dchi2_ast_rescaled_minus_minus_plus"] = o["minus"]["chi2_ast_rescaled"] - o["plus"]["chi2_ast_rescaled"]
    o["helio_best_chi2_phot"] = float(best["chi2"])
    out[name] = o
    print(name, json.dumps({k: ({a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items()} if isinstance(v, dict) else round(v, 2)) for k, v in o.items()}))
json.dump(out, open(f"{D}/geo_branches.json", "w"), indent=1)

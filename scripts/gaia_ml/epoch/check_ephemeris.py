"""Compare the analytic Sun ephemeris (Earth x factor) with the archive's per-transit
parallax factors, and the effect on theta_E of using the analytic P instead.
Run from project folder: python -I scripts/gaia_ml/epoch/check_ephemeris.py"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits, mlcore as mc
from refit_astrometry import EVENTS, RECIPE, TREF, ast_dict, catalogue
out = {}
for name, sid in EVENTS:
    r0 = catalogue(sid)
    c = L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat")
    tr, _ = L.transits_dpac(c, **RECIPE)
    a = ast_dict(tr)
    p = dict(tmax=r0.paczynski2_tmax, u0=r0.paczynski2_u0, tE=r0.paczynski2_te,
             piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east)
    th_arch = fits.fit_ast(a, TREF, p)["x"][5]
    o = {}
    for fac in (1.0, 1.01):
        PN, PE = mc.parallax_NE(a["t"], c.ra0.iloc[0], c.dec0.iloc[0], fac)
        pal = np.cos(a["psi"]) * PN + np.sin(a["psi"]) * PE
        pac = np.sin(a["psi"]) * PN - np.cos(a["psi"]) * PE
        b = dict(a, PN=PN, PE=PE)
        th = fits.fit_ast(b, TREF, p)["x"][5]
        b2 = dict(b, pAL=pal)
        th2 = fits.fit_ast(b2, TREF, p)["x"][5]
        o[f"factor_{fac}"] = dict(rms_dpAL=float(np.std(pal - a["pAL"])), max_dpAL=float(np.max(np.abs(pal - a["pAL"]))),
                                  rms_dpAC=float(np.std(pac - tr.pAC.values)),
                                  dtheta_template_only=float(th - th_arch), dtheta_template_and_design=float(th2 - th_arch))
    out[name] = o
    print(name, json.dumps(o))
json.dump(out, open("results/gaia_ml/epoch/ephemeris_check.json", "w"), indent=1)

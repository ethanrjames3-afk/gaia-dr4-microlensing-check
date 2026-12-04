"""95% upper limits on theta_E for ULENS-073 and ULENS-088 under several choices of the fixed
photometric parameters, including one marginalised over our photometric pi_E profile
(no-blend model, profiled branch; weight exp(-dchi2/2) on the local grid, tmax/u0/tE at that
branch's best fit; each grid point contributes N(theta_i, sigma_defended_i)).
Run after the other scripts: python -I scripts/gaia_ml/epoch/upper_limits.py"""
import os, sys, json
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits
from refit_astrometry import EVENTS, RECIPE, TREF, ast_dict
D = "results/gaia_ml/epoch"
ast = json.load(open(f"{D}/astrometry.json")); ph = json.load(open(f"{D}/photometry.json"))
PRED = {"ULENS-073": (1.37, 3.11), "ULENS-088": (1.38, 3.53)}
out = {}
for name, sid in EVENTS:
    if name not in PRED:
        continue
    a = ast[name]; p = ph[name]
    tr, _ = L.transits_dpac(L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat"), **RECIPE)
    A = ast_dict(tr)
    scale = a["theta_err_defended"] / a["catalogue_branch"]["theta_err"]
    br = p["piE_profile"]["noblend"]["branch"]
    q = p[f"pspl_par_{br}"]
    C2, FS, gi, gj = np.load(f"{D}/profile_{name.replace(' ', '_').replace('#', '')}_noblend.npy")
    wts, mus, sds = [], [], []
    for i in range(gi.shape[0]):
        for j in range(gi.shape[1]):
            d = C2[i, j] - np.nanmin(C2)
            if not np.isfinite(d) or d > 11.8:
                continue
            r = fits.fit_ast(A, TREF, dict(tmax=q["tmax"], u0=q["u0"], tE=q["tE"], piN=gi[i, j], piE=gj[i, j]))
            wts.append(np.exp(-d / 2)); mus.append(r["x"][5]); sds.append(r["err"][5] * scale)
    w, mu, sd = np.array(wts) / np.sum(wts), np.array(mus), np.array(sds)
    cdf = lambda x: np.sum(w * norm.cdf((x - mu) / sd))
    ul = brentq(lambda x: cdf(x) - 0.95, -20, 20)
    own = a["own_photometry_fits"]
    o = dict(predicted=PRED[name],
             catalogue_params=dict(theta=a["theta_defended"], err=a["theta_err_defended"], ul95=a["theta_upper95"]),
             own_plus=dict(theta=own["plus"]["theta"], err=own["plus"]["theta_err"] * scale,
                           ul95=own["plus"]["theta"] + 1.645 * own["plus"]["theta_err"] * scale),
             own_minus=dict(theta=own["minus"]["theta"], err=own["minus"]["theta_err"] * scale,
                            ul95=own["minus"]["theta"] + 1.645 * own["minus"]["theta_err"] * scale),
             marginal_over_own_piE=dict(branch=br, n_grid=int(w.size), theta_mean=float(np.sum(w * mu)),
                                        theta_spread_from_piE=float(np.sqrt(np.sum(w * (mu - np.sum(w * mu)) ** 2))),
                                        ul95=float(ul), grid_touches_edge=p["piE_profile"]["noblend"]["region_touches_local_grid_edge"]))
    o["max_ul95_over_choices"] = max(o["catalogue_params"]["ul95"], o["own_plus"]["ul95"], o["own_minus"]["ul95"], o["marginal_over_own_piE"]["ul95"])
    o["verdict"] = "below predicted range" if o["max_ul95_over_choices"] < PRED[name][0] else "overlaps predicted range"
    out[name] = o
    print(name, json.dumps(o))
json.dump(out, open(f"{D}/upper_limits.json", "w"), indent=1)

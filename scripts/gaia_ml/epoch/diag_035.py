"""ULENS-035 diagnosis: 5-par residuals (fit to non-blended transits) vs scan angle, by the
archive 'blended' transit flag. Run from project folder: python -I scripts/gaia_ml/epoch/diag_035.py"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits
from refit_astrometry import RECIPE, TREF, ast_dict, catalogue
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sid = 4040806872563108736
r0 = catalogue(sid)
tr, _ = L.transits_dpac(L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat"), **RECIPE)
a = ast_dict(tr)
bl = tr.blended.values.astype(bool) | tr.multipeak.values.astype(bool)
r5 = fits.fit_ast(a, TREF, theta=False, mask=~bl)
A = fits.design(a, TREF, theta=False)
res = a["w"] - A @ r5["x"]
psi = np.degrees(a["psi"]) % 360
# a fixed sky offset d (N,E) of the centroid gives AL residual cos(psi) dN + sin(psi) dE
M = np.stack([np.cos(a["psi"]), np.sin(a["psi"])], 1)
w = 1 / a["sig"]
dNE = np.linalg.lstsq(M[bl] * w[bl, None], res[bl] * w[bl], rcond=None)[0]
out = dict(n_blended_or_multipeak=int(bl.sum()), n_blended=int(tr.blended.sum()),
           blended_scan_angles_deg=sorted([round(float(x), 1) for x in psi[tr.blended.values.astype(bool)]]),
           constant_offset_fit_to_blended_resid_mas_NOT_A_POSITION=dict(note="a single fixed sky offset does not describe the flagged residuals (sign changes between psi 315 and 324 deg); kept only as a fit statistic", dN=float(dNE[0]), dE=float(dNE[1]),
                                                         amp=float(np.hypot(*dNE)),
                                                         pa_deg=float(np.degrees(np.arctan2(dNE[1], dNE[0])) % 360)),
           rms_resid_blended_mas=float(np.sqrt(np.mean(res[bl] ** 2))),
           rms_resid_clean_mas=float(np.sqrt(np.mean(res[~bl] ** 2))),
           median_sig_mas=float(np.median(a["sig"])))
print(json.dumps(out, indent=1))
json.dump(out, open("results/gaia_ml/epoch/diag_035.json", "w"), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].errorbar(psi[~bl], res[~bl], a["sig"][~bl], fmt="o", ms=3, color="0.4", label="not flagged")
ax[0].errorbar(psi[bl], res[bl], a["sig"][bl], fmt="s", ms=4, color="C3", label="blended/multipeak flag")
g = np.linspace(0, 360, 361)
ax[0].plot(g, np.cos(np.radians(g)) * dNE[0] + np.sin(np.radians(g)) * dNE[1], "C3:", lw=1,
           label="single fixed offset (poor fit, not a position)")
ax[0].set_xlabel("scan position angle psi [deg]"); ax[0].set_ylabel("AL residual, 5-par fit to unflagged [mas]")
ax[0].legend(fontsize=7)
ax[1].errorbar(a["t"][~bl], res[~bl], a["sig"][~bl], fmt="o", ms=3, color="0.4")
ax[1].errorbar(a["t"][bl], res[bl], a["sig"][bl], fmt="s", ms=4, color="C3")
ax[1].axvline(r0.paczynski2_tmax, ls=":", color="C0")
ax[1].set_xlabel("BJD(TCB) - 2455197.5")
fig.suptitle("ULENS-035 (4040806872563108736): flagged transits carry the large residuals", fontsize=9)
fig.tight_layout(); fig.savefig("results/gaia_ml/epoch/figures/ULENS-035_blend_diagnostic.png", dpi=110)

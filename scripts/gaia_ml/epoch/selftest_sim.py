"""Injection/recovery self-test of the model code on simulated Gaia-like data."""
import sys, numpy as np
sys.path.insert(0, ".")
import mlcore as mc, fits
rng = np.random.default_rng(3)
ra, dec = 189.3856, -66.11137
p = dict(tmax=3488.278, u0=-0.0438, tE=102.69, piN=-0.0309, piE=-0.0621, m0=14.83)
t = np.sort(rng.uniform(1666, 3666, 90))
PN, PE = mc.parallax_NE(t, ra, dec)
psi = rng.uniform(0, 2 * np.pi, t.size)
pAL = np.cos(psi) * PN + np.sin(psi) * PE
ast = dict(t=t, psi=psi, pAL=pAL, PN=PN, PE=PE)
truth = np.array([0.1, -0.2, 0.3, -7.4, 0.06, 0.77])
A = fits.design(ast, 2500.0, p)
sig = np.full(t.size, 0.1)
ast["w"] = A @ truth + rng.normal(0, 0.1, t.size); ast["sig"] = sig
r = fits.fit_ast(ast, 2500.0, p)
print("fit", np.round(r["x"], 3), "err", np.round(r["err"], 3), "chi2dof", round(r["chi2dof"], 2))
pm = dict(p, u0=-p["u0"])
r2 = fits.fit_ast(ast, 2500.0, pm)
print("other u0 sign theta", round(r2["x"][5], 3), r2["chi2dof"])
# photometry
mag = mc.model_mag(t, (p["tmax"], p["u0"], p["tE"], p["piN"], p["piE"], p["m0"]), PN, PE)
mag += rng.normal(0, 0.01, t.size)
for s in (+1, -1):
    f = fits.fit_phot(t, mag, np.full(t.size, 0.01), PN, PE, dict(p, piN=0, piE=0), s, nstart=10)
    print(s, {k: round(f[k], 4) for k in ("tmax", "u0", "tE", "piN", "piE", "m0")}, round(f["chi2"], 1))

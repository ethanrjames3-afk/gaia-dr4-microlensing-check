"""Photometric and astrometric fitting routines (see mlcore for conventions)."""
import numpy as np
from scipy.optimize import least_squares
import mlcore as mc


# ---------------------------------------------------------------- photometry
def dpac_sigma(mag, err):
    """DPAC error inflation (doc eq. 15.26-15.27), used only to compare chi2/dof
    with the catalogue."""
    g = np.maximum(mag, 13.5)
    sexp = 30 * 10 ** (0.17 * g - 5.2)
    return np.sqrt(err ** 2 + sexp ** 2)


def _resid(x, t, mag, sig, PN, PE, blend):
    tmax, u0, lte, piN, piE, m0 = x[:6]
    fs = x[6] if blend else 1.0
    m = mc.model_mag(t, (tmax, u0, np.exp(lte), piN, piE, m0), PN, PE, fs)
    return (mag - m) / sig


def fit_phot(t, mag, sig, PN, PE, start, sign, blend=False, nstart=30, rng=None,
             fs_bounds=(0.01, 1.5)):
    """Multistart least squares for one u0 sign. start: dict tmax,u0,tE,piN,piE,m0."""
    rng = np.random.default_rng(1) if rng is None else rng
    best = None
    lo = [t.min() - 400, 0 if sign > 0 else -3, np.log(1.0), -3, -3, mag.min() - 1]
    hi = [t.max() + 400, 3 if sign > 0 else 0, np.log(3000.0), 3, 3, mag.max() + 1]
    if blend:
        lo.append(fs_bounds[0]); hi.append(fs_bounds[1])
    for k in range(nstart):
        if k == 0:
            x0 = [start["tmax"], sign * max(abs(start["u0"]), 1e-3), np.log(start["tE"]),
                  start["piN"], start["piE"], start["m0"]]
        else:
            x0 = [start["tmax"] + rng.normal(0, 0.2 * start["tE"]),
                  sign * abs(abs(start["u0"]) * np.exp(rng.normal(0, 0.7))),
                  np.log(start["tE"]) + rng.normal(0, 0.4),
                  rng.normal(0, 0.3), rng.normal(0, 0.3), start["m0"] + rng.normal(0, 0.02)]
        if blend:
            x0.append(1.0 if k == 0 else rng.uniform(0.2, 1.2))
        x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
        try:
            r = least_squares(_resid, x0, args=(t, mag, sig, PN, PE, blend),
                              bounds=(lo, hi), x_scale="jac", max_nfev=4000)
        except Exception:
            continue
        c2 = 2 * r.cost
        if best is None or c2 < best[0]:
            best = (c2, r)
    c2, r = best
    x = r.x.copy()
    try:
        J = r.jac
        C = np.linalg.inv(J.T @ J)
        err = np.sqrt(np.diag(C))
    except Exception:
        C = None; err = np.full(len(x), np.nan)
    out = dict(tmax=x[0], u0=x[1], tE=np.exp(x[2]), piN=x[3], piE=x[4], m0=x[5],
               fs=(x[6] if blend else 1.0), chi2=c2, dof=len(t) - len(x), x=x, cov=C,
               err=dict(tmax=err[0], u0=err[1], tE=np.exp(x[2]) * err[2], piN=err[3],
                        piE=err[4], m0=err[5], fs=(err[6] if blend else 0.0)))
    return out


def chi2_phot_params(t, mag, sig, PN, PE, p, fs=1.0):
    m = mc.model_mag(t, (p["tmax"], p["u0"], p["tE"], p["piN"], p["piE"], p["m0"]), PN, PE, fs)
    return float(np.sum(((mag - m) / sig) ** 2))


def best_m0(t, mag, sig, PN, PE, p):
    """baseline magnitude that minimises chi2 for fixed event parameters (linear)."""
    m = mc.model_mag(t, (p["tmax"], p["u0"], p["tE"], p["piN"], p["piE"], 0.0), PN, PE)
    w = 1 / sig ** 2
    return float(np.sum(w * (mag - m)) / np.sum(w))


# ---------------------------------------------------------------- astrometry
def design(ast, tref, p=None, theta=True):
    """ast: dict of arrays t, psi, pAL, PN, PE. p: photometric params dict."""
    s, c = np.sin(ast["psi"]), np.cos(ast["psi"])
    dt = (ast["t"] - tref) / 365.25
    cols = [s, c, ast["pAL"], dt * s, dt * c]
    if theta:
        cols.append(mc.shift_AL(ast["t"], ast["psi"], p["tmax"], p["u0"], p["tE"],
                                p["piN"], p["piE"], ast["PN"], ast["PE"]))
    return np.stack(cols, 1)


def fit_ast(ast, tref, p=None, theta=True, mask=None):
    A = design(ast, tref, p, theta)
    y, sig = ast["w"], ast["sig"]
    if mask is not None:
        A, y, sig = A[mask], y[mask], sig[mask]
    x, C, chi2, r = mc.wls(A, y, sig)
    dof = len(y) - A.shape[1]
    return dict(x=x, err=np.sqrt(np.diag(C)), cov=C, chi2=chi2, dof=dof,
                chi2dof=chi2 / dof, resid=r, A=A)

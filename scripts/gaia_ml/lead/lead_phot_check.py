"""Lead's independent photometric check of the microlensing parallax pi_E (separate from the worker's code):
point-lens fit to the Gaia G epoch photometry with parallax, using the sky-projected parallax vector rebuilt from the
archive's along/across-scan parallax factors of the SAME transits (no ephemeris code).  Then theta_E from the astrometry
at each trial pi_E, giving a mass profile.
Usage: python -I scripts/gaia_ml/lead/lead_phot_check.py EVENT_NO [EVENT_NO ...]"""
import sys, json
import numpy as np, pandas as pd
from scipy.optimize import least_squares
src = open("scripts/gaia_ml/lead/lead_epoch_check.py").read()
src = src[:src.index("for _, r in T.iterrows")].rsplit("out = []", 1)[0]
ns = {}; exec(compile(src, "L", "exec"), ns)
load, fit, T = ns["load"], ns["fit"], ns["T"]
KAPPA = 8.144

def umodel(t, PE, PN, t0, u0, tE, piN, piE_):
    pi = np.hypot(piN, piE_)
    eE, eN = (piE_ / pi, piN / pi) if pi > 0 else (1.0, 0.0)
    qE, qN = eN, -eE                                   # perp_sign = -1 (the convention that reproduces the catalogue)
    upar = (t - t0) / tE + pi * (PE * eE + PN * eN)
    uperp = u0 + pi * (PE * qE + PN * qN)
    return upar, uperp, (eE, eN, qE, qN)

def amp(u2):
    u = np.sqrt(u2)
    return (u2 + 2) / (u * np.sqrt(u2 + 4))

out = {}
for ev in [int(x) for x in sys.argv[1:]]:
    r = T[T.event_no == ev].iloc[0]
    a = load(r.source_id)
    s, c = np.sin(a.psi), np.cos(a.psi)
    a["PE"], a["PN"] = a.pal * s - a.pac * c, a.pal * c + a.pac * s
    ph = pd.read_csv("data/gaia_ml/epoch/raw/%d/epoch_photometry_gaiadm.csv" % r.source_id)
    ph = ph[np.isfinite(ph.g_flux) & (ph.g_flux > 0) & np.isfinite(ph.g_flux_error) & (ph.g_flux_error > 0)].sort_values("g_obs_time")
    # parallax vector at the photometric times: smooth annual curve, interpolated from the astrometric transits
    t = ph.g_obs_time.to_numpy()
    PE, PN = np.interp(t, a.t, a.PE), np.interp(t, a.t, a.PN)
    gap = np.array([np.min(np.abs(a.t.to_numpy() - x)) for x in t])
    keep = gap < 3.0                                   # use photometric transits within 3 d of an astrometric one
    t, PE, PN, F, eF = t[keep], PE[keep], PN[keep], ph.g_flux.to_numpy()[keep], ph.g_flux_error.to_numpy()[keep]
    eF = np.hypot(eF, 0.005 * F)                       # 5 mmag floor
    def resid(p, blend):
        t0, u0, tE, piN, piE_, F0 = p[:6]
        fs = p[6] if blend else 1.0
        up, uq, _ = umodel(t, PE, PN, t0, u0, tE, piN, piE_)
        return (F0 * (fs * amp(up ** 2 + uq ** 2) + 1 - fs) - F) / eF
    F0 = np.median(F)
    res = {}
    for sign in (1, -1):
        for blend in (False, True):
            best = None
            for piN0, piE0 in ((r.paczynski2_parallax_north, r.paczynski2_parallax_east), (0.01, 0.01), (-0.05, 0.05), (0.05, -0.05), (0.1, 0.1), (-0.1, -0.1)):
                p0 = [r.paczynski2_tmax, sign * abs(r.paczynski2_u0), r.paczynski2_te, piN0, piE0, F0] + ([1.0] if blend else [])
                try:
                    f = least_squares(resid, p0, args=(blend,), x_scale=[10, 0.1, 30, 0.05, 0.05, F0] + ([0.3] if blend else []))
                except Exception:
                    continue
                if best is None or f.cost < best.cost:
                    best = f
            res[(sign, blend)] = best
    dof = len(t) - 6
    sc = max(1.0, np.sqrt(2 * min(v.cost for (sg, b), v in res.items() if not b) / dof))      # rescale errors so the best no-blend fit has chi2/dof = 1
    blk = dict(n_phot=int(len(t)), n_phot_dropped_far_from_astrometric_transit=int((~keep).sum()), error_rescale=float(sc), fits={})
    for (sign, blend), f in res.items():
        J = f.jac; cov = np.linalg.inv(J.T @ J) * sc ** 2
        p = f.x; pe = np.sqrt(np.diag(cov))
        blk["fits"]["u0%s_%s" % ("+" if sign > 0 else "-", "blend" if blend else "noblend")] = dict(
            chi2_rescaled=float(2 * f.cost / sc ** 2), t0=float(p[0]), u0=float(p[1]), tE=float(p[2]), piN=float(p[3]), piN_err=float(pe[3]), piE=float(p[4]), piE_err=float(pe[4]),
            pi_abs=float(np.hypot(p[3], p[4])), fs=float(p[6]) if blend else 1.0, fs_err=float(pe[6]) if blend else 0.0)
    # profile over (piN, piE) for the no-blend model on the preferred sign, with theta_E from the astrometry at each point
    pref = min(((sg, b) for (sg, b) in res if not b), key=lambda k: res[k].cost)
    fb = res[pref]
    tref = 0.5 * (a.t.min() + a.t.max())
    grid = []
    rng = np.random.default_rng(1)
    J = fb.jac; cov = np.linalg.inv(J.T @ J) * sc ** 2
    for k in range(400):                                # draws from the photometric covariance (Gaussian approximation)
        p = rng.multivariate_normal(fb.x, cov)
        if p[2] <= 0:
            continue
        up, uq, (eE, eN, qE, qN) = umodel(a.t.to_numpy(), a.PE.to_numpy(), a.PN.to_numpy(), p[0], p[1], p[2], p[3], p[4])
        tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (up ** 2 + uq ** 2 + 2.0)
        pp, ee, c2, n = fit(a, tm.to_numpy() if hasattr(tm, "to_numpy") else tm, tref)
        th = rng.normal(pp[5], ee[5] * max(1.0, np.sqrt(c2)))
        grid.append((np.hypot(p[3], p[4]), pp[5], th, th / (KAPPA * np.hypot(p[3], p[4]))))
    g = np.array(grid)
    pos = g[:, 2] > 0
    blk["joint"] = dict(pref="u0%s" % ("+" if pref[0] > 0 else "-"), pi_abs_16_50_84=[float(x) for x in np.percentile(g[:, 0], [16, 50, 84])],
                        theta_16_50_84=[float(x) for x in np.percentile(g[:, 2], [16, 50, 84])], frac_theta_positive=float(pos.mean()),
                        mass_16_50_84=[float(x) for x in np.percentile(g[pos, 3], [16, 50, 84])] if pos.any() else None,
                        mass_2p5_97p5=[float(x) for x in np.percentile(g[pos, 3], [2.5, 97.5])] if pos.any() else None)
    out[str(ev)] = blk
    print(r.what); print(json.dumps(blk, indent=1))
json.dump(out, open("results/gaia_ml/lead/lead_phot_check.json", "w"), indent=1)

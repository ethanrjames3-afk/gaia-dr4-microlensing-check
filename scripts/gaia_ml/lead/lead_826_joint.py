"""Lead: joint photometry + astrometry profile for DPAC #0826 over the size of the microlensing parallax, both u0 signs,
with the blend fraction fs free but bounded to [0.3, 1] and with fs fixed at 1.  At every grid point the astrometric
linear fit (5 parameters + theta_E) is solved inside the objective, so theta_E and the mass are self-consistent with
that pi_E.  Unblended centroid template is used throughout (a blend would dilute the shift further)."""
import sys, json, numpy as np, pandas as pd
from scipy.optimize import least_squares
sys.argv = ["x"]
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
EV = int(sys.argv[1]) if len(sys.argv) > 1 else 826
r = T[T.event_no == 826].iloc[0]
a = load(r.source_id); s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
aPE, aPN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
ta, wa, ea = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy(); tref = 0.5 * (ta.min() + ta.max())
ph = pd.read_csv("data/gaia_ml/epoch/raw/%d/epoch_photometry_gaiadm.csv" % r.source_id)
ph = ph[np.isfinite(ph.g_flux) & (ph.g_flux > 0) & (ph.g_flux_error > 0)].sort_values("g_obs_time")
t = ph.g_obs_time.to_numpy(); k = np.array([np.min(np.abs(ta - x)) for x in t]) < 3
t, F, eF = t[k], ph.g_flux.to_numpy()[k], ph.g_flux_error.to_numpy()[k]; eF = np.hypot(eF, 0.005 * F)
PE, PN = np.interp(t, ta, aPE), np.interp(t, ta, aPN)
dt = (ta - tref) / 365.25
A5 = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c])

def astro(t0, u0, tE, piN, piE_):
    up, uq, (eE, eN, qE, qN) = umodel(ta, aPE, aPN, t0, u0, tE, piN, piE_)
    tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (up ** 2 + uq ** 2 + 2.0)
    A = np.column_stack([A5, tm]) / ea[:, None]
    p, *_ = np.linalg.lstsq(A, wa / ea, rcond=None)
    cov = np.linalg.inv(A.T @ A)
    return (wa / ea - A @ p), p[5], np.sqrt(cov[5, 5])

def run(pi, sign, fs_free):
    best = None
    for phi0 in np.linspace(0, 2 * np.pi, 9)[:-1]:
        def resid(q):
            t0, u0, tE, phi, F0 = q[:5]; fs = q[5] if fs_free else 1.0
            piN, piE_ = pi * np.cos(phi), pi * np.sin(phi)
            up, uq, _ = umodel(t, PE, PN, t0, u0, tE, piN, piE_)
            rp = (F0 * (fs * amp(up ** 2 + uq ** 2) + 1 - fs) - F) / eF
            ra_, _, _ = astro(t0, u0, tE, piN, piE_)
            return np.concatenate([rp, ra_])
        q0 = [r.paczynski2_tmax, sign * 0.65, 100.0, phi0, np.median(F)] + ([0.9] if fs_free else [])
        lo = [2350, 0.01 if sign > 0 else -3.0, 20, -10, 0] + ([0.3] if fs_free else [])
        hi = [2500, 3.0 if sign > 0 else -0.01, 400, 10, np.inf] + ([1.0] if fs_free else [])
        try:
            f = least_squares(resid, q0, bounds=(lo, hi), x_scale=[10, 0.1, 30, 0.5, np.median(F)] + ([0.2] if fs_free else []))
        except Exception as e:
            continue
        if best is None or f.cost < best.cost:
            best = f
    q = best.x; fs = q[5] if fs_free else 1.0
    piN, piE_ = pi * np.cos(q[3]), pi * np.sin(q[3])
    up, uq, _ = umodel(t, PE, PN, q[0], q[1], q[2], piN, piE_)
    c_ph = float(np.sum(((q[4] * (fs * amp(up ** 2 + uq ** 2) + 1 - fs) - F) / eF) ** 2))
    ra_, th, the = astro(q[0], q[1], q[2], piN, piE_)
    return dict(pi=pi, sign=sign, fs_free=fs_free, chi2_phot=c_ph, chi2_ast=float(np.sum(ra_ ** 2)), chi2_tot=float(2 * best.cost), t0=float(q[0]), u0=float(q[1]), tE=float(q[2]),
                piN=float(piN), piE=float(piE_), fs=float(fs), theta=float(th), theta_err=float(the), mass=float(th / (8.144 * pi)))

rows = []
for fs_free in (False, True):
    for sign in (1, -1):
        for pi in (0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.185, 0.22, 0.27, 0.33, 0.39, 0.5):
            rows.append(run(pi, sign, fs_free)); print(rows[-1], flush=True)
d = pd.DataFrame(rows); d["dchi2"] = d.chi2_tot - d.chi2_tot.min()
d.to_csv("results/gaia_ml/lead/lead_826_joint.csv", index=False)
pd.set_option("display.width", 220)
print(d[["fs_free", "sign", "pi", "chi2_phot", "chi2_ast", "dchi2", "u0", "tE", "fs", "theta", "theta_err", "mass"]].round(3).to_string(index=False))
ok = d[d.dchi2 <= 4]
print("n_phot %d n_ast %d ; within dchi2<=4: mass %.2f - %.2f ; theta %.2f - %.2f ; pi %.3f - %.3f" % (len(t), len(ta), ok.mass.min(), ok.mass.max(), ok.theta.min(), ok.theta.max(), ok.pi.min(), ok.pi.max()))
ok9 = d[d.dchi2 <= 9]; print("within dchi2<=9: mass %.2f - %.2f" % (ok9.mass.min(), ok9.mass.max()))

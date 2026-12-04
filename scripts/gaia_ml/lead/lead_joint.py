"""Lead: joint photometry + astrometry profile over the size of the microlensing parallax for one event, with options
used in the validation: scale the photometric errors, drop astrometric transits near the peak, leave one visit out.
Usage: python -I scripts/gaia_ml/lead/lead_joint.py EVENT_NO TAG [--phot-scale X] [--drop-peak-days D] [--grid a,b,c] [--loo]"""
import sys, json, argparse, numpy as np, pandas as pd
from scipy.optimize import least_squares
ap = argparse.ArgumentParser(); ap.add_argument("ev", type=int); ap.add_argument("tag")
ap.add_argument("--phot-scale", type=float, default=1.0); ap.add_argument("--drop-peak-days", type=float, default=0.0)
ap.add_argument("--grid", default="0.03,0.05,0.07,0.09,0.11,0.13,0.15,0.185,0.22,0.27,0.33,0.39,0.5"); ap.add_argument("--loo", action="store_true")
ap.add_argument("--signs", default="1,-1"); ap.add_argument("--no-blend", action="store_true")
A = ap.parse_args(); argv = sys.argv; sys.argv = ["x"]
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
r = T[T.event_no == A.ev].iloc[0]
a0 = load(r.source_id)
ph0 = pd.read_csv("data/gaia_ml/epoch/raw/%d/epoch_photometry_gaiadm.csv" % r.source_id)
ph0 = ph0[np.isfinite(ph0.g_flux) & (ph0.g_flux > 0) & (ph0.g_flux_error > 0)].sort_values("g_obs_time")

def setup(a, ph):
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    D = dict(s=s, c=c, aPE=a.pal.to_numpy() * s - a.pac.to_numpy() * c, aPN=a.pal.to_numpy() * c + a.pac.to_numpy() * s, ta=a.t.to_numpy(), wa=a.w.to_numpy(), ea=a.e.to_numpy())
    D["tref"] = 0.5 * (D["ta"].min() + D["ta"].max()); dt = (D["ta"] - D["tref"]) / 365.25
    D["A5"] = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c])
    t = ph.g_obs_time.to_numpy(); k = np.array([np.min(np.abs(a0.t.to_numpy() - x)) for x in t]) < 3
    t, F, eF = t[k], ph.g_flux.to_numpy()[k], ph.g_flux_error.to_numpy()[k]
    D.update(t=t, F=F, eF=np.hypot(eF, 0.005 * F) * A.phot_scale)
    s0, c0 = np.sin(a0.psi.to_numpy()), np.cos(a0.psi.to_numpy())
    D["PE"] = np.interp(t, a0.t, a0.pal.to_numpy() * s0 - a0.pac.to_numpy() * c0); D["PN"] = np.interp(t, a0.t, a0.pal.to_numpy() * c0 + a0.pac.to_numpy() * s0)
    return D

def astro(D, t0, u0, tE, piN, piE_):
    up, uq, (eE, eN, qE, qN) = umodel(D["ta"], D["aPE"], D["aPN"], t0, u0, tE, piN, piE_)
    tm = -((up * eE + uq * qE) * D["s"] + (up * eN + uq * qN) * D["c"]) / (up ** 2 + uq ** 2 + 2.0)
    M = np.column_stack([D["A5"], tm]) / D["ea"][:, None]
    p, *_ = np.linalg.lstsq(M, D["wa"] / D["ea"], rcond=None)
    return (D["wa"] / D["ea"] - M @ p), p[5], np.sqrt(np.linalg.inv(M.T @ M)[5, 5])

def run(D, pi, sign, fs_free, nstart=8):
    best = None; F0 = np.median(D["F"]); u0c = max(abs(r.paczynski2_u0), 0.02)
    for phi0 in np.linspace(0, 2 * np.pi, nstart + 1)[:-1]:
        def resid(q):
            t0, u0, tE, phi, f0 = q[:5]; fs = q[5] if fs_free else 1.0
            piN, piE_ = pi * np.cos(phi), pi * np.sin(phi)
            up, uq, _ = umodel(D["t"], D["PE"], D["PN"], t0, u0, tE, piN, piE_)
            return np.concatenate([(f0 * (fs * amp(up ** 2 + uq ** 2) + 1 - fs) - D["F"]) / D["eF"], astro(D, t0, u0, tE, piN, piE_)[0]])
        q0 = [r.paczynski2_tmax, sign * u0c, r.paczynski2_te, phi0, F0] + ([0.9] if fs_free else [])
        lo = [r.paczynski2_tmax - 60, 1e-4 if sign > 0 else -3.0, 10, -10, 0] + ([0.3] if fs_free else [])
        hi = [r.paczynski2_tmax + 60, 3.0 if sign > 0 else -1e-4, 500, 10, np.inf] + ([1.0] if fs_free else [])
        try:
            f = least_squares(resid, q0, bounds=(lo, hi), x_scale=[10, 0.1 * max(u0c, 0.1), 30, 0.5, F0] + ([0.2] if fs_free else []))
        except Exception:
            continue
        if best is None or f.cost < best.cost:
            best = f
    q = best.x; fs = q[5] if fs_free else 1.0; piN, piE_ = pi * np.cos(q[3]), pi * np.sin(q[3])
    up, uq, _ = umodel(D["t"], D["PE"], D["PN"], q[0], q[1], q[2], piN, piE_)
    c_ph = float(np.sum(((q[4] * (fs * amp(up ** 2 + uq ** 2) + 1 - fs) - D["F"]) / D["eF"]) ** 2))
    ra_, th, the = astro(D, q[0], q[1], q[2], piN, piE_)
    return dict(pi=pi, sign=sign, fs_free=fs_free, chi2_phot=c_ph, chi2_ast=float(np.sum(ra_ ** 2)), chi2_tot=float(2 * best.cost), t0=float(q[0]), u0=float(q[1]), tE=float(q[2]),
                piN=float(piN), piE=float(piE_), fs=float(fs), theta=float(th), theta_err=float(the), mass=float(th / (8.144 * pi)))

a = a0
if A.drop_peak_days > 0:
    a = a0[np.abs(a0.t - r.paczynski2_tmax) > A.drop_peak_days].reset_index(drop=True)
D = setup(a, ph0)
grid = [float(x) for x in A.grid.split(",")]; signs = [int(x) for x in A.signs.split(",")]
rows = [run(D, pi, sg, ff) for ff in ((False,) if A.no_blend else (False, True)) for sg in signs for pi in grid]
d = pd.DataFrame(rows); d["dchi2"] = d.chi2_tot - d.chi2_tot.min()
d.to_csv("results/gaia_ml/lead/joint_%d_%s.csv" % (A.ev, A.tag), index=False)
b = d.loc[d.dchi2.idxmin()]
summ = dict(event=A.ev, tag=A.tag, phot_scale=A.phot_scale, drop_peak_days=A.drop_peak_days, n_phot=int(len(D["t"])), n_ast=int(len(D["ta"])),
            best=dict(pi=float(b.pi), sign=int(b.sign), fs=float(b.fs), theta=float(b.theta), theta_err=float(b.theta_err), mass=float(b.mass), chi2_phot=float(b.chi2_phot), chi2_ast=float(b.chi2_ast), tE=float(b.tE), u0=float(b.u0)),
            other_sign_min_dchi2=float(d[d.sign != b.sign].dchi2.min()) if (d.sign != b.sign).any() else None,
            mass_dchi2_le_4=[float(d[d.dchi2 <= 4].mass.min()), float(d[d.dchi2 <= 4].mass.max())], mass_dchi2_le_9=[float(d[d.dchi2 <= 9].mass.min()), float(d[d.dchi2 <= 9].mass.max())],
            theta_dchi2_le_4=[float(d[d.dchi2 <= 4].theta.min()), float(d[d.dchi2 <= 4].theta.max())], pi_dchi2_le_4=[float(d[d.dchi2 <= 4].pi.min()), float(d[d.dchi2 <= 4].pi.max())],
            theta_vs_pi_best_sign_noblend={("%.3f" % x.pi): round(float(x.theta), 3) for _, x in d[(d.sign == b.sign) & (~d.fs_free)].iterrows()})
if A.loo:
    # leave one visit out (visits = transits within 1.5 d), photometry AND astrometry, at the best-fit grid neighbourhood
    vis = np.cumsum(np.r_[True, np.diff(ph0.g_obs_time.to_numpy()) > 1.5]); out = []
    for v in np.unique(vis):
        tv = ph0.g_obs_time.to_numpy()[vis == v]
        ph = ph0[vis != v]; aa = a[(a.t < tv.min() - 0.75) | (a.t > tv.max() + 0.75)].reset_index(drop=True)
        Dv = setup(aa, ph)
        rr = [run(Dv, pi, int(b.sign), False, nstart=4) for pi in grid]
        bb = min(rr, key=lambda x: x["chi2_tot"])
        out.append(dict(visit_t=float(tv.mean()), n=int(len(tv)), pi=bb["pi"], theta=bb["theta"], mass=bb["mass"]))
    summ["leave_one_visit_out"] = dict(n_visits=len(out), pi_min=min(o["pi"] for o in out), pi_max=max(o["pi"] for o in out), mass_min=min(o["mass"] for o in out), mass_max=max(o["mass"] for o in out),
                                       theta_min=min(o["theta"] for o in out), theta_max=max(o["theta"] for o in out), most_influential=sorted(out, key=lambda o: abs(o["mass"] - b.mass))[-3:])
json.dump(summ, open("results/gaia_ml/lead/joint_%d_%s.json" % (A.ev, A.tag), "w"), indent=1); print(json.dumps(summ, indent=1))

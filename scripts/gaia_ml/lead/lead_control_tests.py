"""Lead: tests of candidate explanations for the low Gaia Einstein radius of the control event Gaia19bld
(catalogue and refits about 0.5 mas; published 0.755-0.765 mas).  Linear fits to the along-scan epoch astrometry with
the trajectory held at our own Gaia-only photometric solution (or the catalogue's), plus extra terms per hypothesis.
Usage: python -I scripts/gaia_ml/lead/lead_control_tests.py [EVENT_NO]"""
import sys, json, numpy as np, pandas as pd
EV = int(sys.argv[1]) if len(sys.argv) > 1 else 18
sys.argv = ["x"]
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
r = T[T.event_no == EV].iloc[0]
a = load(r.source_id)
J = json.load(open("results/gaia_ml/lead/lead_phot_check.json")).get(str(EV), {}).get("fits", {})
own = J.get("u0-_noblend") if EV in (18, 826) else None
TRAJ = dict(catalogue=(r.paczynski2_tmax, r.paczynski2_u0, r.paczynski2_te, r.paczynski2_parallax_north, r.paczynski2_parallax_east))
if own:
    TRAJ["own_gaia_only"] = (own["t0"], own["u0"], own["tE"], own["piN"], own["piE"])
if EV == 18:   # published ground+Spitzer values (Rybicki et al. 2022), used AS IF heliocentric: a sensitivity test only
    TRAJ["published_as_if_heliocentric"] = (TRAJ["own_gaia_only"][0], -0.0192, 107.06, -0.0378, -0.0731)
DR3_PM = {18: (-7.4322500840, 0.0942071630, 0.0193, 0.0232), 826: (-1.7052810187, -7.1279513831, 0.160, 0.184)}[EV] if EV in (18, 826) else None

s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
t, w, e = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy()
tref = 0.5 * (t.min() + t.max()); dt = (t - tref) / 365.25

def tmpl(tr):
    t0, u0, tE, piN, piE_ = tr
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, t0, u0, tE, piN, piE_)
    u2 = up ** 2 + uq ** 2
    return -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (u2 + 2.0), amp(u2), np.sqrt(u2), (t - t0) / tE

def fit(cols, names, y=None, keep=None, err_scale=1.0):
    y = w if y is None else y
    k = np.ones(len(t), bool) if keep is None else keep
    A = np.column_stack(cols)[k] / (e[k, None] * err_scale)
    cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y[k] / (e[k] * err_scale))
    chi2 = float(np.sum((y[k] / (e[k] * err_scale) - A @ p) ** 2))
    return dict(n=int(k.sum()), chi2=chi2, dof=int(k.sum() - len(names)), **{n_: [float(p[i]), float(np.sqrt(cov[i, i]))] for i, n_ in enumerate(names)})

base_cols = [s, c, a.pal.to_numpy(), dt * s, dt * c]; base_names = ["dra", "ddec", "varpi", "pmra", "pmdec"]
out = {}
for tname, tr in TRAJ.items():
    tm, A, u, tau = tmpl(tr)
    g = 1.0 - 1.0 / A                                   # light-centre weight of anything that does not brighten with the source
    dm = 2.5 * np.log10(A)
    R = {}
    R["M0_base"] = fit(base_cols + [tm], base_names + ["thetaE"])
    R["M1_offset_blend"] = fit(base_cols + [tm, g * s, g * c], base_names + ["thetaE", "blendE", "blendN"])
    R["M2_AL_magnitude_term"] = fit(base_cols + [tm, dm], base_names + ["thetaE", "al_per_mag"])
    R["M3_both"] = fit(base_cols + [tm, g * s, g * c, dm], base_names + ["thetaE", "blendE", "blendN", "al_per_mag"])
    R["M0_no_lensing"] = fit(base_cols, base_names)
    R["M1_blend_only_no_lensing"] = fit(base_cols + [g * s, g * c], base_names + ["blendE", "blendN"])
    if DR3_PM:
        y = w - (DR3_PM[0] * dt * s + DR3_PM[1] * dt * c)
        R["M4_pm_fixed_to_DR3"] = fit([s, c, a.pal.to_numpy(), tm], ["dra", "ddec", "varpi", "thetaE"], y=y)
        for sgn, lab in ((1, "plus"), (-1, "minus")):     # DR3 proper motion shifted by one sigma in each coordinate
            y2 = w - ((DR3_PM[0] + sgn * DR3_PM[2]) * dt * s + (DR3_PM[1] + sgn * DR3_PM[3]) * dt * c)
            R["M4_pm_DR3_%s_1sigma" % lab] = fit([s, c, a.pal.to_numpy(), tm], ["dra", "ddec", "varpi", "thetaE"], y=y2)
        R["M5_pm_fixed_plus_blend"] = fit([s, c, a.pal.to_numpy(), tm, g * s, g * c], ["dra", "ddec", "varpi", "thetaE", "blendE", "blendN"], y=y)
    R["W_pre_peak_only"] = fit(base_cols + [tm], base_names + ["thetaE"], keep=tau < -0.1)
    R["W_within_3tE"] = fit(base_cols + [tm], base_names + ["thetaE"], keep=np.abs(tau) < 3)
    R["W_exclude_within_1tE"] = fit(base_cols + [tm], base_names + ["thetaE"], keep=np.abs(tau) > 1)
    R["W_baseline_brightness_only(A<1.1)"] = fit(base_cols + [tm], base_names + ["thetaE"], keep=A < 1.1)
    R["W_brightened_only_excluded(A<1.5)"] = fit(base_cols + [tm], base_names + ["thetaE"], keep=A < 1.5)
    R["coverage"] = dict(n=int(len(t)), n_pre=int((tau < 0).sum()), n_post=int((tau > 0).sum()), tau_min=float(tau.min()), tau_max=float(tau.max()),
                         n_with_A_gt_1p1=int((A > 1.1).sum()), n_with_A_gt_2=int((A > 2).sum()), max_A_at_a_transit=float(A.max()))
    # how much of a 0.765 mas signal with the PUBLISHED geometry would this fit recover? (noise-free projection)
    if EV == 18 and tname != "published_as_if_heliocentric":
        tm_pub = tmpl(TRAJ["published_as_if_heliocentric"])[0]
        R["projection_of_published_geometry"] = fit(base_cols + [tm], base_names + ["thetaE"], y=0.765 * tm_pub)["thetaE"][0] / 0.765
    out[tname] = R
json.dump(out, open("results/gaia_ml/control/control_tests_%d.json" % EV, "w"), indent=1)
for tname, R in out.items():
    print("== trajectory:", tname, R["coverage"])
    for k, v in R.items():
        if isinstance(v, dict) and "thetaE" in v:
            ex = "  ".join("%s %+.3f±%.3f" % (n_, v[n_][0], v[n_][1]) for n_ in ("blendE", "blendN", "al_per_mag", "pmra", "pmdec", "varpi") if n_ in v)
            print("  %-36s thetaE %+.3f ± %.3f   chi2 %.1f / %d   %s" % (k, v["thetaE"][0], v["thetaE"][1], v["chi2"], v["dof"], ex))
        elif isinstance(v, dict) and "chi2" in v:
            print("  %-36s (no lensing term)        chi2 %.1f / %d   %s" % (k, v["chi2"], v["dof"], "  ".join("%s %+.3f±%.3f" % (n_, v[n_][0], v[n_][1]) for n_ in ("blendE", "blendN") if n_ in v)))
        elif not isinstance(v, dict):
            print("  %-36s %.3f" % (k, v))

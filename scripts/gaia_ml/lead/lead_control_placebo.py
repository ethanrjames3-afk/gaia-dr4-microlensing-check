"""Lead: same-field placebo test for the control event Gaia19bld.
Comparison stars of similar brightness and colour within a few arcminutes are observed in the same Gaia scans.
(1) Fit the control's lensing template to each comparison star: the spread of those placebo Einstein radii is the real
    noise of this measurement in this field, including errors shared between stars.
(2) Average the comparison stars' along-scan residuals transit by transit (the common mode), subtract it from the
    control and refit.
Usage: python -I scripts/gaia_ml/lead/lead_control_placebo.py"""
import os, sys, json, numpy as np, pandas as pd
sys.argv = ["x"]
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
o = json.load(open("results/gaia_ml/lead/lead_phot_check.json"))["18"]["fits"]["u0-_noblend"]
TR = (o["t0"], o["u0"], o["tE"], o["piN"], o["piE"])

def prep(a):
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
    t = a.t.to_numpy(); tref = 2716.8; dt = (t - tref) / 365.25
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, *TR)
    tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (up ** 2 + uq ** 2 + 2.0)
    return np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c]), tm, (t - TR[0]) / TR[2]

def lsq(M, y, e):
    A = M / e[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y / e); return p, np.sqrt(np.diag(cov)), y - M @ p

ctl = load(5860179620698137600)
Bc, tmc, tauc = prep(ctl)
p0, e0, _ = lsq(np.column_stack([Bc, tmc]), ctl.w.to_numpy(), ctl.e.to_numpy())
load.__globals__["RAW"] = "data/gaia_ml/control_comp"      # the loader reads its folder from its own module globals
cand = pd.read_csv("results/gaia_ml/control/comparison_candidates.csv").sort_values("sep")
rows, res = [], {}
for r in cand.itertuples(index=False):
    sid = int(r.source_id)      # itertuples keeps the 64-bit integer exact (iterrows would cast it to float)
    if not os.path.exists("data/gaia_ml/control_comp/%d/epoch_astrometry.dat" % sid):
        continue
    try:
        a = load(sid)
    except Exception as ex:
        print(sid, "load failed", repr(ex)[:80]); continue
    if len(a) < 40 or not np.isfinite(a.pac).all():
        continue
    B, tm, tau = prep(a)
    p5, e5, r5 = lsq(B, a.w.to_numpy(), a.e.to_numpy())
    chi5 = float(np.sum((r5 / a.e.to_numpy()) ** 2) / (len(a) - 5))
    p6, e6, _ = lsq(np.column_stack([B, tm]), a.w.to_numpy(), a.e.to_numpy())
    rows.append(dict(source_id=sid, sep_deg=r.sep, g=r.phot_g_mean_mag, bp_rp=r.bp_rp, n=len(a), chi2_dof_5par=chi5, theta_placebo=p6[5], theta_err=e6[5], z=p6[5] / e6[5],
                     n_post=int((tau > 0).sum())))
    res[sid] = pd.DataFrame(dict(t=a.t.to_numpy(), r=r5, e=a.e.to_numpy() * max(1.0, np.sqrt(chi5))))
P = pd.DataFrame(rows); P.to_csv("results/gaia_ml/control/placebo_stars.csv", index=False)
ok = P[P.chi2_dof_5par < 3]                       # drop comparison stars that are themselves badly behaved
z = ok.theta_placebo.to_numpy()
out = dict(control_thetaE=[float(p0[5]), float(e0[5])], n_comparison=int(len(P)), n_used=int(len(ok)),
           placebo_mean=float(z.mean()), placebo_std=float(z.std(ddof=1)), placebo_robust_std=float(1.4826 * np.median(np.abs(z - np.median(z)))),
           placebo_median_formal_error=float(ok.theta_err.median()), placebo_z_std=float(ok.z.std(ddof=1)), placebo_min=float(z.min()), placebo_max=float(z.max()),
           placebo_values=[round(float(x), 3) for x in np.sort(z)])
out["shortfall_in_placebo_sigmas"] = float((p0[5] - 0.765) / max(out["placebo_std"], 1e-9))
# common mode per control transit
tc = ctl.t.to_numpy(); cm, cme, ncm = np.zeros(len(tc)), np.full(len(tc), np.nan), np.zeros(len(tc), int)
for i, t0 in enumerate(tc):
    v, w = [], []
    for sid in ok.source_id:
        d = res[int(sid)]; j = np.argmin(np.abs(d.t.to_numpy() - t0))
        if abs(d.t.to_numpy()[j] - t0) < 0.01:
            v.append(d.r.to_numpy()[j]); w.append(1 / d.e.to_numpy()[j] ** 2)
    if len(v) >= 5:
        v, w = np.array(v), np.array(w); cm[i] = np.sum(v * w) / w.sum(); ncm[i] = len(v)
        cme[i] = max(1 / np.sqrt(w.sum()), np.std(v, ddof=1) / np.sqrt(len(v)))
has = ncm >= 5
out["common_mode"] = dict(n_control_transits=int(len(tc)), n_with_common_mode=int(has.sum()), median_n_stars=float(np.median(ncm[has])) if has.any() else 0,
                          rms_mas=float(np.sqrt(np.mean(cm[has] ** 2))) if has.any() else None, median_err_mas=float(np.nanmedian(cme[has])) if has.any() else None,
                          chi2_vs_zero_per_transit=float(np.mean((cm[has] / cme[has]) ** 2)) if has.any() else None)
if has.sum() > 60:
    _, _, r5c = lsq(Bc, ctl.w.to_numpy(), ctl.e.to_numpy())
    out["common_mode"]["correlation_with_control_5par_residuals"] = float(np.corrcoef(cm[has], r5c[has])[0, 1])
    y = ctl.w.to_numpy() - np.where(has, cm, 0.0); e = np.where(has, np.hypot(ctl.e.to_numpy(), cme), ctl.e.to_numpy())
    p1, e1, r1 = lsq(np.column_stack([Bc, tmc]), y, e)
    out["control_after_common_mode_subtraction"] = dict(thetaE=[float(p1[5]), float(e1[5])], chi2=float(np.sum((r1 / e) ** 2)), dof=int(len(tc) - 6))
    k = has
    p2, e2, r2 = lsq(np.column_stack([Bc, tmc])[k], ctl.w.to_numpy()[k], ctl.e.to_numpy()[k])
    out["control_same_transits_without_subtraction"] = dict(thetaE=[float(p2[5]), float(e2[5])], chi2=float(np.sum((r2 / ctl.e.to_numpy()[k]) ** 2)), n=int(k.sum()))
    # common mode in the informative bins
    for lab, m in (("tau -3..-1", (tauc >= -3) & (tauc < -1)), ("tau -1..0", (tauc >= -1) & (tauc < 0)), ("tau > 0", tauc > 0)):
        mm = m & has
        out["common_mode"]["mean_in_" + lab] = [int(mm.sum()), float(np.mean(cm[mm])) if mm.any() else None, float(np.sqrt(np.mean(cm[mm] ** 2))) if mm.any() else None]
json.dump(out, open("results/gaia_ml/control/placebo_summary.json", "w"), indent=1); print(json.dumps(out, indent=1))
print(P.round(3).to_string(index=False))

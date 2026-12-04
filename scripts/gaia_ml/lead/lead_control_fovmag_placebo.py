"""Lead: is the per-field-of-view brightness term seen for the control real, or something any star in these scans shows?
(1) Placebo: the control's brightening curve, split by field of view, fitted to each comparison star (which never
    brightened).  The spread of those coefficients is the real noise of the term in this field.
(2) Overlap: the comparison stars' mean residual per transit (the common mode) subtracted from the control, and the
    term refitted.  If the term were a calibration error shared by all stars near the peak dates, it would vanish.
Usage: python -I scripts/gaia_ml/lead/lead_control_fovmag_placebo.py"""
import os, sys, csv, json, numpy as np, pandas as pd
sys.argv = ["x"]; csv.field_size_limit(10**9)
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, umodel, amp = ns["load"], ns["umodel"], ns["amp"]
o = json.load(open("results/gaia_ml/lead/lead_phot_check.json"))["18"]["fits"]["u0-_noblend"]
CTL = 5860179620698137600

def prep(folder, sid):
    load.__globals__["RAW"] = folder; a = load(sid)
    rows = list(csv.DictReader(open(os.path.join(folder, str(sid), "epoch_astrometry.dat"), newline="")))
    tt = np.array([np.nanmean([float(x) for x in q["obs_time_tcb"].strip("()").split(",")]) / 86400e9 for q in rows]); tid = np.array([int(q["transit_id"]) for q in rows])
    fov = np.array([1 + ((tid[np.argmin(np.abs(tt - t))] >> 15) & 3) for t in a.t])
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
    t, w, e = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy(); dt = (t - 2716.8) / 365.25
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, o["t0"], o["u0"], o["tE"], o["piN"], o["piE"])
    u2 = up ** 2 + uq ** 2; tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (u2 + 2.0); dm = 2.5 * np.log10(amp(u2))
    B = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c])
    return dict(t=t, w=w, e=e, B=B, tm=tm, m1=dm * (fov == 1), m2=dm * (fov == 2), ok=bool(np.isfinite(a.pac).all()))

def lsq(M, y, e):
    A = M / e[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y / e); r = y - M @ p
    return p, np.sqrt(np.diag(cov)), r, float(np.sum((r / e) ** 2))

c = prep("data/gaia_ml/epoch/raw", CTL)
full = np.column_stack([c["B"], c["tm"], c["m1"], c["m2"]])
pb, eb, _, chib = lsq(np.column_stack([c["B"], c["tm"]]), c["w"], c["e"])
pf, ef, _, chif = lsq(full, c["w"], c["e"])
out = dict(control=dict(base=dict(chi2=chib, thetaE=[float(pb[5]), float(eb[5])]),
                        with_term=dict(chi2=chif, thetaE=[float(pf[5]), float(ef[5])], fov1=[float(pf[6]), float(ef[6])], fov2=[float(pf[7]), float(ef[7])])))
# (1) placebo
rows, res = [], {}
for sid in sorted(int(x) for x in os.listdir("data/gaia_ml/control_comp")):
    try:
        d = prep("data/gaia_ml/control_comp", sid)
    except Exception as ex:
        print(sid, repr(ex)[:80]); continue
    if len(d["t"]) < 40 or not d["ok"]:
        continue
    p5, _, r5, chi5 = lsq(d["B"], d["w"], d["e"]); chi5 /= len(d["t"]) - 5
    p, e, _, chi = lsq(np.column_stack([d["B"], d["m1"], d["m2"]]), d["w"], d["e"])
    rows.append(dict(source_id=sid, n=len(d["t"]), chi2_dof_5par=chi5, fov1=p[5], fov1_err=e[5], fov2=p[6], fov2_err=e[6], diff=p[5] - p[6],
                     chi2_drop=chi5 * (len(d["t"]) - 5) - chi))
    res[sid] = (d["t"], r5, d["e"] * max(1.0, np.sqrt(chi5)))
P = pd.DataFrame(rows); P = P[P.chi2_dof_5par < 3]
P.to_csv("results/gaia_ml/control/fovmag_placebo_stars.csv", index=False)
cd = pf[6] - pf[7]
out["placebo"] = dict(n=int(len(P)),
                      fov1_mean=float(P.fov1.mean()), fov1_std=float(P.fov1.std(ddof=1)), fov1_median_formal=float(P.fov1_err.median()), fov1_z_std=float((P.fov1 / P.fov1_err).std(ddof=1)),
                      fov2_mean=float(P.fov2.mean()), fov2_std=float(P.fov2.std(ddof=1)), fov2_median_formal=float(P.fov2_err.median()), fov2_z_std=float((P.fov2 / P.fov2_err).std(ddof=1)),
                      diff_mean=float(P["diff"].mean()), diff_std=float(P["diff"].std(ddof=1)), chi2_drop_median=float(P.chi2_drop.median()), chi2_drop_max=float(P.chi2_drop.max()),
                      control_fov1_in_placebo_sigmas=float((pf[6] - P.fov1.mean()) / P.fov1.std(ddof=1)),
                      control_fov2_in_placebo_sigmas=float((pf[7] - P.fov2.mean()) / P.fov2.std(ddof=1)),
                      control_diff=float(cd), control_diff_in_placebo_sigmas=float((cd - P["diff"].mean()) / P["diff"].std(ddof=1)),
                      n_placebo_with_abs_diff_ge_control=int((P["diff"].abs() >= abs(cd)).sum()),
                      control_chi2_drop=float(chib - chif), n_placebo_with_chi2_drop_ge_control=int((P.chi2_drop >= chib - chif).sum()))
# (2) overlap with the common mode
tc = c["t"]; cm, cme, ncm = np.zeros(len(tc)), np.zeros(len(tc)), np.zeros(len(tc), int)
for i, t0 in enumerate(tc):
    v, wt = [], []
    for sid in P.source_id:
        t, r, e = res[int(sid)]; j = np.argmin(np.abs(t - t0))
        if abs(t[j] - t0) < 0.01:
            v.append(r[j]); wt.append(1 / e[j] ** 2)
    if len(v) >= 5:
        v, wt = np.array(v), np.array(wt); cm[i] = np.sum(v * wt) / wt.sum(); ncm[i] = len(v)
        cme[i] = max(1 / np.sqrt(wt.sum()), np.std(v, ddof=1) / np.sqrt(len(v)))
has = ncm >= 5; y = c["w"] - np.where(has, cm, 0.0); e2 = np.where(has, np.hypot(c["e"], cme), c["e"])
p1, s1, _, chi1 = lsq(np.column_stack([c["B"], c["tm"]]), y, e2)
p2, s2, _, chi2 = lsq(full, y, e2)
out["after_common_mode_subtraction"] = dict(n_transits_with_common_mode=int(has.sum()), base=dict(chi2=chi1, thetaE=[float(p1[5]), float(s1[5])]),
                                            with_term=dict(chi2=chi2, thetaE=[float(p2[5]), float(s2[5])], fov1=[float(p2[6]), float(s2[6])], fov2=[float(p2[7]), float(s2[7])]))
# does the common mode itself follow the brightening curve?  (it should not: those stars did not brighten)
pc, sc, _, _ = lsq(np.column_stack([np.ones(int(has.sum())), c["m1"][has], c["m2"][has]]), cm[has], cme[has])
out["common_mode_regressed_on_term"] = dict(fov1=[float(pc[1]), float(sc[1])], fov2=[float(pc[2]), float(sc[2])])
json.dump(out, open("results/gaia_ml/control/fovmag_placebo.json", "w"), indent=1); print(json.dumps(out, indent=1))
print(P.round(3).to_string(index=False))

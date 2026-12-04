"""Lead: brightness-dependent along-scan offset allowed to differ between Gaia's two fields of view (their optics differ).
Usage: python -I scripts/gaia_ml/lead/lead_control_fovmag.py"""
import sys, csv, json, numpy as np
sys.argv = ["x"]; csv.field_size_limit(10**9)
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
J = json.load(open("results/gaia_ml/lead/lead_phot_check.json")); out = {}
for EV in (18, 826):
    r = T[T.event_no == EV].iloc[0]; a = load(r.source_id); o = J[str(EV)]["fits"]["u0-_noblend"]
    rows = list(csv.DictReader(open("data/gaia_ml/epoch/raw/%d/epoch_astrometry.dat" % r.source_id, newline="")))
    tt = np.array([np.nanmean([float(x) for x in q["obs_time_tcb"].strip("()").split(",")]) / 86400e9 for q in rows]); tid = np.array([int(q["transit_id"]) for q in rows])
    fov = np.array([1 + ((tid[np.argmin(np.abs(tt - t))] >> 15) & 3) for t in a.t])
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
    t, w, e = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy(); dt = (t - 0.5 * (t.min() + t.max())) / 365.25
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, o["t0"], o["u0"], o["tE"], o["piN"], o["piE"])
    u2 = up ** 2 + uq ** 2; tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (u2 + 2.0); dm = 2.5 * np.log10(amp(u2))
    B = [s, c, a.pal.to_numpy(), dt * s, dt * c]
    def f(cols, names):
        M = np.column_stack(cols) / e[:, None]; cov = np.linalg.inv(M.T @ M); p = cov @ M.T @ (w / e)
        return dict(chi2=float(np.sum((w / e - M @ p) ** 2)), dof=int(len(t) - len(names)), **{n: [float(p[i]), float(np.sqrt(cov[i, i]))] for i, n in enumerate(names) if i >= 5})
    n5 = ["a", "b", "c", "d", "e"]
    out[str(EV)] = dict(base=f(B + [tm], n5 + ["thetaE"]),
                        mag_term_per_fov=f(B + [tm, dm * (fov == 1), dm * (fov == 2)], n5 + ["thetaE", "al_per_mag_fov1", "al_per_mag_fov2"]),
                        constant_offset_per_fov=f(B + [tm, (fov == 1).astype(float)], n5 + ["thetaE", "fov1_minus_fov2_offset"]),
                        mag_term_and_offset_per_fov=f(B + [tm, dm * (fov == 1), dm * (fov == 2), (fov == 1).astype(float)], n5 + ["thetaE", "al_per_mag_fov1", "al_per_mag_fov2", "fov1_minus_fov2_offset"]))
json.dump(out, open("results/gaia_ml/control/control_fovmag.json", "w"), indent=1)
for ev, b in out.items():
    print("event", ev)
    for k, v in b.items():
        print("  %-30s chi2 %.1f/%d  " % (k, v["chi2"], v["dof"]) + "  ".join("%s %+.3f±%.3f" % (n, x[0], x[1]) for n, x in v.items() if isinstance(x, list)))

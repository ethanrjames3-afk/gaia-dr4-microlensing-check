"""Lead: is the split between Gaia's two fields of view seen for the control also present in comparison stars?
Usage: python -I scripts/gaia_ml/lead/lead_control_fov_placebo.py"""
import os, sys, csv, json, numpy as np, pandas as pd
sys.argv = ["x"]; csv.field_size_limit(10**9)
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, umodel, amp = ns["load"], ns["umodel"], ns["amp"]
o = json.load(open("results/gaia_ml/lead/lead_phot_check.json"))["18"]["fits"]["u0-_noblend"]
def two_field(folder, sid):
    load.__globals__["RAW"] = folder; a = load(sid)
    rows = list(csv.DictReader(open(os.path.join(folder, str(sid), "epoch_astrometry.dat"), newline="")))
    tt = np.array([np.nanmean([float(x) for x in q["obs_time_tcb"].strip("()").split(",")]) / 86400e9 for q in rows]); tid = np.array([int(q["transit_id"]) for q in rows])
    fov = np.array([1 + ((tid[np.argmin(np.abs(tt - t))] >> 15) & 3) for t in a.t])
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
    t, w, e = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy(); dt = (t - 2716.8) / 365.25
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, o["t0"], o["u0"], o["tE"], o["piN"], o["piE"])
    u2 = up ** 2 + uq ** 2; tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (u2 + 2.0); A = amp(u2); tau = (t - o["t0"]) / o["tE"]
    M = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c, tm * (fov == 1), tm * (fov == 2)]) / e[:, None]
    cov = np.linalg.inv(M.T @ M); p = cov @ M.T @ (w / e); d = p[5] - p[6]; de = np.sqrt(cov[5, 5] + cov[6, 6] - 2 * cov[5, 6])
    # how the informative transits split between the fields
    info = dict(n_post_fov1=int(((tau > 0) & (fov == 1)).sum()), n_post_fov2=int(((tau > 0) & (fov == 2)).sum()),
                n_m3_m1_fov1=int(((tau > -3) & (tau < -1) & (fov == 1)).sum()), n_m3_m1_fov2=int(((tau > -3) & (tau < -1) & (fov == 2)).sum()),
                mean_brightening_mag_post_fov1=float(np.mean(2.5 * np.log10(A[(tau > 0) & (fov == 1)]))) if ((tau > 0) & (fov == 1)).any() else None,
                mean_brightening_mag_post_fov2=float(np.mean(2.5 * np.log10(A[(tau > 0) & (fov == 2)]))) if ((tau > 0) & (fov == 2)).any() else None)
    return float(p[5]), float(p[6]), float(d), float(de), info
c1, c2, cd, cde, cinfo = two_field("data/gaia_ml/epoch/raw", 5860179620698137600)
rows = []
for sid in sorted(int(x) for x in os.listdir("data/gaia_ml/control_comp")):
    try:
        a, b, d, de, _ = two_field("data/gaia_ml/control_comp", sid); rows.append(dict(source_id=sid, fov1=a, fov2=b, diff=d, diff_err=de, z=d / de))
    except Exception as ex:
        print(sid, repr(ex)[:80])
P = pd.DataFrame(rows)
out = dict(control=dict(fov1=c1, fov2=c2, diff=cd, diff_err=cde, z=cd / cde, **cinfo), n_comparison=int(len(P)),
           comparison_fov1_mean=float(P.fov1.mean()), comparison_fov2_mean=float(P.fov2.mean()), comparison_diff_mean=float(P["diff"].mean()), comparison_diff_std=float(P["diff"].std(ddof=1)),
           comparison_z_std=float(P.z.std(ddof=1)), comparison_max_abs_z=float(P.z.abs().max()), n_comparison_with_abs_z_ge_2p5=int((P.z.abs() >= 2.5).sum()),
           control_diff_in_comparison_sigmas=float((cd - P["diff"].mean()) / P["diff"].std(ddof=1)))
json.dump(out, open("results/gaia_ml/control/fov_placebo.json", "w"), indent=1); print(json.dumps(out, indent=1))

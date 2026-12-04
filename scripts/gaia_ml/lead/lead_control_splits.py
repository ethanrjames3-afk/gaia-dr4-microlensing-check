"""Lead: instrument-side splits for the control (and #0826): Einstein radius from each of Gaia's two fields of view,
from each half of the scan directions, and with each visit's weight capped.  A strong disagreement between
halves would point to an instrument or calibration effect rather than the sky.
Usage: python -I scripts/gaia_ml/lead/lead_control_splits.py"""
import sys, csv, json, numpy as np, pandas as pd
sys.argv = ["x"]; csv.field_size_limit(10**9)
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel = ns["load"], ns["T"], ns["umodel"]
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
    tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (up ** 2 + uq ** 2 + 2.0)
    M = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c, tm])
    def f(k, err=None):
        err = e if err is None else err
        A = M[k] / err[k, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (w[k] / err[k]); return [float(p[5]), float(np.sqrt(cov[5, 5])), int(k.sum())]
    al = np.ones(len(t), bool); psi = np.rad2deg(a.psi.to_numpy()) % 360
    # two-field model: separate Einstein radius per field of view, common standard parameters
    M2 = np.column_stack([M[:, :5], tm * (fov == 1), tm * (fov == 2)]); A2 = M2 / e[:, None]; cov2 = np.linalg.inv(A2.T @ A2); p2 = cov2 @ A2.T @ (w / e)
    d = p2[5] - p2[6]; de = np.sqrt(cov2[5, 5] + cov2[6, 6] - 2 * cov2[5, 6])
    M3 = np.column_stack([M[:, :5], tm * (psi < 180), tm * (psi >= 180)]); A3 = M3 / e[:, None]; cov3 = np.linalg.inv(A3.T @ A3); p3 = cov3 @ A3.T @ (w / e)
    d3 = p3[5] - p3[6]; de3 = np.sqrt(cov3[5, 5] + cov3[6, 6] - 2 * cov3[5, 6])
    out[str(EV)] = dict(all=f(al), n_fov1=int((fov == 1).sum()), n_fov2=int((fov == 2).sum()),
                        per_field_common_parameters=dict(fov1=[float(p2[5]), float(np.sqrt(cov2[5, 5]))], fov2=[float(p2[6]), float(np.sqrt(cov2[6, 6]))], difference=[float(d), float(de)], difference_sigma=float(d / de)),
                        per_scan_half_common_parameters=dict(psi_0_180=[float(p3[5]), float(np.sqrt(cov3[5, 5]))], psi_180_360=[float(p3[6]), float(np.sqrt(cov3[6, 6]))], difference_sigma=float(d3 / de3)),
                        error_floor_0p1mas=f(al, np.hypot(e, 0.1)), error_floor_0p2mas=f(al, np.hypot(e, 0.2)), equal_weights=f(al, np.full(len(t), np.median(e))))
json.dump(out, open("results/gaia_ml/control/control_splits.json", "w"), indent=1); print(json.dumps(out, indent=1))

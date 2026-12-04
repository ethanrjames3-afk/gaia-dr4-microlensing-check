"""Lead: where in time does the control's data prefer 0.5 mas over the published 0.765 mas, and how much of the
answer rests on which part of the time series?  Also the same coverage numbers for #0826.
Usage: python -I scripts/gaia_ml/lead/lead_control_where.py"""
import sys, json, numpy as np, pandas as pd
sys.argv = ["x"]
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read(); src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
J = json.load(open("results/gaia_ml/lead/lead_phot_check.json"))
out = {}
for EV, pub in ((18, 0.765), (826, None)):
    r = T[T.event_no == EV].iloc[0]; a = load(r.source_id); o = J[str(EV)]["fits"]["u0-_noblend"]
    s, c = np.sin(a.psi.to_numpy()), np.cos(a.psi.to_numpy())
    PE, PN = a.pal.to_numpy() * s - a.pac.to_numpy() * c, a.pal.to_numpy() * c + a.pac.to_numpy() * s
    t, w, e = a.t.to_numpy(), a.w.to_numpy(), a.e.to_numpy(); tref = 0.5 * (t.min() + t.max()); dt = (t - tref) / 365.25
    up, uq, (eE, eN, qE, qN) = umodel(t, PE, PN, o["t0"], o["u0"], o["tE"], o["piN"], o["piE"])
    u2 = up ** 2 + uq ** 2; tm = -((up * eE + uq * qE) * s + (up * eN + uq * qN) * c) / (u2 + 2.0); A = amp(u2); tau = (t - o["t0"]) / o["tE"]
    B = np.column_stack([s, c, a.pal.to_numpy(), dt * s, dt * c])
    def solve(cols, y, sig):
        M = cols / sig[:, None]; cov = np.linalg.inv(M.T @ M); p = cov @ M.T @ (y / sig); return p, np.sqrt(np.diag(cov)), (y - cols @ p) / sig
    p, pe, res_free = solve(np.column_stack([B, tm]), w, e)
    blk = dict(thetaE=[float(p[5]), float(pe[5])], chi2_free=float(np.sum(res_free ** 2)), n=int(len(t)), n_post_peak=int((tau > 0).sum()), tau_range=[float(tau.min()), float(tau.max())],
               max_brightening_mag_at_a_transit=float(2.5 * np.log10(A.max())), n_brightened_more_than_0p1mag=int((2.5 * np.log10(A) > 0.1).sum()))
    # information content: share of the Fisher information on theta_E (after projecting out the 5 standard parameters) by time bin
    Bw, tw = B / e[:, None], tm / e
    proj = tw - Bw @ np.linalg.lstsq(Bw, tw, rcond=None)[0]
    bins = [(-99, -8), (-8, -3), (-3, -1), (-1, -0.15), (-0.15, 0.15), (0.15, 1), (1, 99)]
    blk["information_share_by_tau_bin"] = {"%g..%g" % b: [int(((tau >= b[0]) & (tau < b[1])).sum()), float(np.sum(proj[(tau >= b[0]) & (tau < b[1])] ** 2) / np.sum(proj ** 2))] for b in bins}
    # scatter by phase: reduced chi2 of the free fit in each bin
    blk["chi2_per_point_by_tau_bin"] = {"%g..%g" % b: float(np.mean(res_free[(tau >= b[0]) & (tau < b[1])] ** 2)) if ((tau >= b[0]) & (tau < b[1])).any() else None for b in bins}
    if pub:
        p2, _, res_fix = solve(B, w - pub * tm, e)
        blk["delta_chi2_fixed_minus_free"] = float(np.sum(res_fix ** 2) - np.sum(res_free ** 2))
        blk["delta_chi2_by_tau_bin"] = {"%g..%g" % b: float(np.sum(res_fix[(tau >= b[0]) & (tau < b[1])] ** 2) - np.sum(res_free[(tau >= b[0]) & (tau < b[1])] ** 2)) for b in bins}
    # error models: (i) rescale all errors by sqrt(chi2/dof); (ii) add a jitter in quadrature to transits brightened by > 0.1 mag so their chi2/point is 1
    k = 2.5 * np.log10(A) > 0.1
    jit = 0.0
    if k.sum() > 6:
        for jit in np.arange(0, 1.0, 0.005):
            e2 = np.where(k, np.hypot(e, jit), e); _, _, rr = solve(np.column_stack([B, tm]), w, e2)
            if np.mean(rr[k] ** 2) <= 1.0: break
    e2 = np.where(k, np.hypot(e, jit), e); pj, pje, rj = solve(np.column_stack([B, tm]), w, e2)
    blk["with_jitter_on_brightened_transits"] = dict(jitter_mas=float(jit), thetaE=[float(pj[5]), float(pje[5])], chi2=float(np.sum(rj ** 2)))
    # jitter on every transit so the whole fit has chi2/dof = 1
    for ja in np.arange(0, 1.0, 0.005):
        e3 = np.hypot(e, ja); pa, pae, ra = solve(np.column_stack([B, tm]), w, e3)
        if np.sum(ra ** 2) <= len(t) - 6: break
    blk["with_jitter_on_all_transits"] = dict(jitter_mas=float(ja), thetaE=[float(pa[5]), float(pae[5])])
    if pub:
        blk["pull_vs_published"] = dict(stated=float((p[5] - pub) / pe[5]), jitter_brightened=float((pj[5] - pub) / pje[5]), jitter_all=float((pa[5] - pub) / pae[5]))
    out[str(EV)] = blk
json.dump(out, open("results/gaia_ml/control/control_where.json", "w"), indent=1); print(json.dumps(out, indent=1))

"""Lens mass from our own numbers: theta_E (astrometric fit with OUR no-blend level-2 parameters,
photometrically preferred u0 branch, error = catalogue-choice defended error scaled to that fit)
and |pi_E| from our photometric profile (range of |pi_E| inside the 2-D Delta chi2 < 2.30 region, no-blend
model, and also the blend model). Monte Carlo: theta ~ N, |pi_E| ~ split normal from the interval.
Run after refit_photometry.py and refit_astrometry.py:  python -I scripts/gaia_ml/epoch/mass_own.py"""
import json
import numpy as np
D = "results/gaia_ml/epoch"
ast = json.load(open(f"{D}/astrometry.json"))
ph = json.load(open(f"{D}/photometry.json"))
KAPPA = 8.144
rng = np.random.default_rng(5)
out = {}
for name, a in ast.items():
    if name not in ph:
        continue
    p = ph[name]
    of = a.get("own_photometry_fits", {})
    if not of:
        continue
    # branch: minimise photometric chi2 + astrometric chi2 / (catalogue-branch chi2/dof)  (rescaled astrometry)
    s2 = max(1.0, a["catalogue_branch"]["chi2dof"])
    comb = {b: p[f"pspl_par_{b}"]["chi2"] + of[b]["chi2"] / s2 for b in of}
    br = min(comb, key=comb.get)
    other = "minus" if br == "plus" else "plus"
    own = of[br]
    scale = a["theta_err_defended"] / a["catalogue_branch"]["theta_err"]
    th, sth = own["theta"], own["theta_err"] * scale
    o = dict(branch=br, combined_chi2=comb, delta_chi2_combined_other_minus_chosen=comb[other] - comb[br],
             delta_chi2_phot_other_minus_chosen=p[f"pspl_par_{other}"]["chi2"] - p[f"pspl_par_{br}"]["chi2"],
             delta_chi2_astro_rescaled_other_minus_chosen=(of[other]["chi2"] - of[br]["chi2"]) / s2,
             theta=th, theta_err=sth, theta_upper95=th + 1.645 * sth,
             theta_other_branch=of[other]["theta"], theta_other_branch_err=of[other]["theta_err"] * scale)
    for model in ("noblend", "blend"):
        pr = dict(p["piE_profile"][model])
        q = p[f"pspl_{'par' if model == 'noblend' else 'blend'}_{br}"]
        if pr["branch"] != br:
            # profile was computed for the other branch: fall back to formal errors of this branch's fit
            pa = float(np.hypot(q["piN"], q["piE"]))
            spa = float(np.hypot(q["piN"] * q["err"]["piN"], q["piE"] * q["err"]["piE"]) / max(pa, 1e-9))
            pr = dict(best_piE_abs=pa, piE_abs_1sigma_2d=[max(pa - spa, 1e-4), pa + spa])
            o[model + "_piE_source"] = "formal errors (profile was run for the other branch)"
        else:
            o[model + "_piE_source"] = "profile, 2-D Delta chi2 < 2.30 range of |pi_E|"
        best = pr["best_piE_abs"]
        iv = pr["piE_abs_1sigma_2d"]  # 2-D (Delta chi2<2.30) range of |pi_E|: conservative; the 1-D envelope is grid-binned
        if iv is None:
            continue
        lo, hi = min(iv[0], best), max(iv[1], best)
        n = 200000
        s = np.where(rng.random(n) < 0.5, -1, 1)
        pie = best + np.where(s < 0, -(best - lo), hi - best) * np.abs(rng.normal(size=n))
        pie = pie[pie > 0][: n // 2]
        tt = rng.normal(th, sth, pie.size)
        m = tt / (KAPPA * pie)
        good = tt > 0
        o[model] = dict(piE_abs=best, piE_1sigma=[lo, hi], piE_frac_err=float((hi - lo) / 2 / best) if best > 0 else None,
                        mass_point=float(th / (KAPPA * best)) if best > 0 else None,
                        mass_q16_50_84=[float(x) for x in np.percentile(m[good], [16, 50, 84])] if good.any() else None,
                        mass_upper95=float(np.percentile(np.where(good, m, 0), 95)),
                        frac_theta_le_0=float(1 - good.mean()))
    out[name] = o
    print(name, json.dumps(o))
json.dump(out, open(f"{D}/mass_own.json", "w"), indent=1)

# ---------------------------------------------------------------------------------------------
# Reportability and a theta/pi_E-consistent mass: for each grid point of our photometric pi_E
# profile (local grid, profiled branch, tmax/u0/tE held at that branch's best fit - an
# approximation) refit theta_E astrometrically and draw M = theta_i/(kappa |pi_E,i|) with
# theta ~ N(theta_i, defended-scaled sigma_i), weight exp(-dchi2_phot/2). Done for the no-blend
# and the blend model (blend: theta from the blend-model trajectory, NOT corrected for dilution).
# A mass is reported only if dchi2(pi_E = 0) > 9 in the no-blend profile AND P(theta<=0) < 0.01.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits as F
from refit_astrometry import EVENTS, RECIPE, TREF, ast_dict
SIDS = dict(EVENTS)
for name in list(out):
    p = ph[name]; a = ast[name]
    o = out[name]
    z0 = p["piE_profile"]["noblend"]["dchi2_at_zero_parallax"]
    pth = max(o.get(m, {}).get("frac_theta_le_0", 1.0) for m in ("noblend",) if m in o) if "noblend" in o else 1.0
    o["piE_measured"] = bool(z0 > 9)
    o["mass_reportable"] = bool(z0 > 9 and pth < 0.01)
    if not o["mass_reportable"]:
        o["mass_note"] = ("NOT reportable: " + ("pi_E not measured by our photometry (dchi2 at pi_E=0 = %.1f); " % z0 if z0 <= 9 else "")
                          + ("P(theta<=0) = %.2f; " % pth if pth >= 0.01 else "")
                          + "use the theta_E upper limit instead; the mass is unbounded above")
        for m in ("noblend", "blend"):
            if m in o:
                o[m].pop("mass_q16_50_84", None); o[m].pop("mass_upper95", None); o[m].pop("mass_point", None)
        continue
    tr, _ = L.transits_dpac(L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{SIDS[name]}/epoch_astrometry.dat"), **RECIPE)
    A = ast_dict(tr)
    scale = a["theta_err_defended"] / a["catalogue_branch"]["theta_err"]
    for model in ("noblend", "blend"):
        pr = p["piE_profile"][model]
        q = p[f"pspl_{'par' if model == 'noblend' else 'blend'}_{pr['branch']}"]
        C2, FS, gi, gj = np.load(f"{D}/profile_{name.replace(' ', '_').replace('#', '')}_{model}.npy")
        Ms, Ws, ths = [], [], []
        for i in range(gi.shape[0]):
            for j in range(gi.shape[1]):
                d = C2[i, j] - np.nanmin(C2)
                if not np.isfinite(d) or d > 11.8:
                    continue
                r = F.fit_ast(A, TREF, dict(tmax=q["tmax"], u0=q["u0"], tE=q["tE"], piN=gi[i, j], piE=gj[i, j]))
                ths.append(r["x"][5])
                k = 400
                tt = rng.normal(r["x"][5], r["err"][5] * scale, k)
                Ms.append(tt / (KAPPA * np.hypot(gi[i, j], gj[i, j]))); Ws.append(np.full(k, np.exp(-d / 2)))
        Ms, Ws = np.concatenate(Ms), np.concatenate(Ws)
        good = Ms > 0
        def wq(x, w, qs):
            o_ = np.argsort(x); c = np.cumsum(w[o_]) / np.sum(w[o_])
            return [float(x[o_][np.searchsorted(c, qq)]) for qq in qs]
        r_best = F.fit_ast(A, TREF, dict(tmax=q["tmax"], u0=q["u0"], tE=q["tE"], piN=q["piN"], piE=q["piE"]))
        o[model + "_marginal"] = dict(branch=pr["branch"], theta_at_best=float(r_best["x"][5]),
                                      theta_err_at_best=float(r_best["err"][5] * scale),
                                      fs=float(q["fs"]),
                                      theta_range_over_grid=[float(min(ths)), float(max(ths))],
                                      mass_q16_50_84=wq(Ms[good], Ws[good], [0.16, 0.5, 0.84]),
                                      mass_q2p5_97p5=wq(Ms[good], Ws[good], [0.025, 0.975]),
                                      frac_mass_le_0=float(np.sum(Ws[~good]) / np.sum(Ws)),
                                      note="theta and pi_E varied jointly on the profile grid; tmax,u0,tE held at best"
                                           + ("; blend: theta not corrected for dilution by the blend light" if model == "blend" else ""))
    print(name, "marginal", json.dumps({m: o.get(m + "_marginal") for m in ("noblend", "blend")}))
json.dump(out, open(f"{D}/mass_own.json", "w"), indent=1)

"""Own fits of the G-band DR4 epoch light curves (EPOCH_PHOTOMETRY, DATAMODEL_GAIA csv).

Run from the project folder (takes a few minutes; run in background):
    python -I scripts/gaia_ml/epoch/refit_photometry.py
Writes results/gaia_ml/epoch/photometry.json and light-curve figures.

Model: point-source point-lens with annual parallax in the heliocentric formalism (mlcore), observer
at 1.01 x Earth (analytic Sun ephemeris). Fits for u0>0 and u0<0, (a) no blending (DPAC level 2),
(b) free source fraction fs (G band). Errors: sigma_mag = 1.0857 / g_flux_over_error, plus a floor
added in quadrature so that the blend fit of the better branch has chi2/dof = 1 (reported).
pi_E errors from a profile over a (piN, piE) grid with all other parameters re-optimised.
"""
import os, sys, json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fits, mlcore as mc
from refit_astrometry import EVENTS, catalogue

OUT = "results/gaia_ml/epoch"
FIG = OUT + "/figures"


def load_lc(sid):
    d = pd.read_csv(f"data/gaia_ml/epoch/raw/{sid}/epoch_photometry_gaiadm.csv")
    d = d[np.isfinite(d.g_mag) & np.isfinite(d.g_flux_over_error) & (d.g_flux_over_error > 0)]
    t = d.g_obs_time.values
    o = np.argsort(t)
    return t[o], d.g_mag.values[o], (1.0857 / d.g_flux_over_error.values)[o], d.iloc[o]


def fit_all(t, mag, sig, PN, PE, start, nstart=40):
    out = {}
    for blend in (False, True):
        for s, br in ((1, "plus"), (-1, "minus")):
            out[("pspl_blend_" if blend else "pspl_par_") + br] = fits.fit_phot(
                t, mag, sig, PN, PE, start, s, blend=blend, nstart=nstart, rng=np.random.default_rng(11))
    return out


def clean(f):
    keep = ("tmax", "u0", "tE", "piN", "piE", "m0", "fs", "chi2", "dof", "err")
    r = {k: (float(f[k]) if not isinstance(f[k], dict) else {a: float(b) for a, b in f[k].items()}) for k in keep}
    r["chi2dof"] = r["chi2"] / r["dof"]
    r["piE_abs"] = float(np.hypot(r["piN"], r["piE"]))
    return r


def profile_piE(t, mag, sig, PN, PE, best, sign, blend, gridN, gridE):
    """chi2 over a (piN, piE) grid, other parameters re-optimised from the best fit."""
    from scipy.optimize import least_squares
    C2 = np.full((gridN.size, gridE.size), np.nan)
    FS = np.full_like(C2, np.nan)
    x0 = [best["tmax"], best["u0"], np.log(best["tE"]), best["m0"]] + ([best["fs"]] if blend else [])
    lo = [t.min() - 400, 0 if sign > 0 else -3, 0.0, mag.min() - 1] + ([0.01] if blend else [])
    hi = [t.max() + 400, 3 if sign > 0 else 0, np.log(3000.0), mag.max() + 1] + ([1.5] if blend else [])

    def res(x, pn, pe):
        fs = x[4] if blend else 1.0
        m = mc.model_mag(t, (x[0], x[1], np.exp(x[2]), pn, pe, x[3]), PN, PE, fs)
        return (mag - m) / sig
    for i, pn in enumerate(gridN):
        for j, pe in enumerate(gridE):
            bestc = None
            for xs in (x0, [x0[0], x0[1] * 0.7, x0[2] + 0.2] + x0[3:]):
                xs = np.clip(xs, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
                try:
                    r = least_squares(res, xs, args=(pn, pe), bounds=(lo, hi), x_scale="jac", max_nfev=600)
                except Exception:
                    continue
                if bestc is None or r.cost < bestc.cost:
                    bestc = r
            C2[i, j] = 2 * bestc.cost
            if blend:
                FS[i, j] = bestc.x[4]
    return C2, FS


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    only = sys.argv[1:]
    path = OUT + "/photometry.json"
    allres = json.load(open(path)) if os.path.exists(path) else {}
    for name, sid in EVENTS:
        if only and name not in only:
            continue
        f = f"data/gaia_ml/epoch/raw/{sid}/epoch_photometry_gaiadm.csv"
        if not os.path.exists(f):
            print(name, "no photometry file"); continue
        r0 = catalogue(sid)
        t, mag, sig0, df = load_lc(sid)
        ra, dec = float(r0.get("ra", np.nan)) if "ra" in r0 else np.nan, np.nan
        g = pd.read_csv("data/gaia_ml/raw/ml_gaia_source.csv")
        gs = g[g.source_id == sid].iloc[0]
        ra, dec = gs.ra, gs.dec
        PN, PE = mc.parallax_NE(t, ra, dec, 1.01)
        start = dict(tmax=r0.paczynski2_tmax, u0=abs(r0.paczynski2_u0), tE=r0.paczynski2_te,
                     piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east, m0=r0.paczynski2_g0)
        # pass 1 with formal errors + 3 mmag floor, 5-sigma robust clip against the best no-blend model
        sig = np.hypot(sig0, 0.003)
        f1 = fit_all(t, mag, sig, PN, PE, start, nstart=15)
        b1 = min(f1.values(), key=lambda z: z["chi2"])
        mres = mag - mc.model_mag(t, (b1["tmax"], b1["u0"], b1["tE"], b1["piN"], b1["piE"], b1["m0"]), PN, PE, b1["fs"])
        z = mres / sig
        sc = 1.4826 * np.median(np.abs(z - np.median(z)))
        keep = np.abs(z - np.median(z)) < 5 * max(sc, 1.0)
        t, mag, sig0, PN, PE = t[keep], mag[keep], sig0[keep], PN[keep], PE[keep]
        # error floor so that the best blend fit has chi2/dof = 1
        fb = min((f1["pspl_blend_plus"], f1["pspl_blend_minus"]), key=lambda z: z["chi2"])
        def c2dof(floor):
            s_ = np.hypot(sig0, floor)
            m = mc.model_mag(t, (fb["tmax"], fb["u0"], fb["tE"], fb["piN"], fb["piE"], fb["m0"]), PN, PE, fb["fs"])
            return np.sum(((mag - m) / s_) ** 2) / (len(t) - 7) - 1
        floor = brentq(c2dof, 0.0, 0.5) if c2dof(0.0) > 0 else 0.0
        sig = np.hypot(sig0, floor)
        F = fit_all(t, mag, sig, PN, PE, start)
        res = {k: clean(v) for k, v in F.items()}
        # catalogue level-2 parameters evaluated on our data (m0 re-optimised), and with DPAC error inflation
        pc = dict(tmax=r0.paczynski2_tmax, u0=r0.paczynski2_u0, tE=r0.paczynski2_te,
                  piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east, m0=r0.paczynski2_g0)
        res["catalogue_level2_chi2_our_errors"] = fits.chi2_phot_params(t, mag, sig, PN, PE, pc)
        res["catalogue_level2_chi2_dpac_errors_G_only"] = fits.chi2_phot_params(t, mag, fits.dpac_sigma(mag, sig0), PN, PE, pc)
        res["own_best_level2_chi2dof_dpac_errors_G_only"] = None
        bpar = min((F["pspl_par_plus"], F["pspl_par_minus"]), key=lambda z: z["chi2"])
        res["own_best_level2_chi2dof_dpac_errors_G_only"] = fits.chi2_phot_params(
            t, mag, fits.dpac_sigma(mag, sig0), PN, PE, bpar) / (len(t) - 6)
        res["n_points"] = int(len(t)); res["n_clipped"] = int((~keep).sum())
        res["error_floor_mag"] = float(floor)
        # blending required?  delta chi2 between no-blend and blend for each branch
        for br in ("plus", "minus"):
            res[f"delta_chi2_noblend_minus_blend_{br}"] = res[f"pspl_par_{br}"]["chi2"] - res[f"pspl_blend_{br}"]["chi2"]
        res["delta_chi2_minus_branch_minus_plus_noblend"] = res["pspl_par_minus"]["chi2"] - res["pspl_par_plus"]["chi2"]
        # observer = Earth (factor 1.0) instead of 1.01: refit the better no-blend branch
        PN0, PE0 = mc.parallax_NE(t, ra, dec, 1.0)
        sgn = 1 if res["pspl_par_plus"]["chi2"] <= res["pspl_par_minus"]["chi2"] else -1
        fe = fits.fit_phot(t, mag, sig, PN0, PE0, dict(bpar, u0=abs(bpar["u0"])), sgn, nstart=10)
        res["earth_vs_gaia_factor"] = dict(dpiN=float(fe["piN"] - bpar["piN"]), dpiE=float(fe["piE"] - bpar["piE"]),
                                           dtE=float(fe["tE"] - bpar["tE"]), du0=float(fe["u0"] - bpar["u0"]),
                                           dchi2=float(fe["chi2"] - bpar["chi2"]))
        # pi_E profiles (better branch of each model): local grid centred on the best fit
        # (+-max(5 formal sigma, 0.04), 21x21) and a coarse wide grid (+-0.6, step 0.05)
        prof = {}
        for blend in (False, True):
            key = ("pspl_blend_" if blend else "pspl_par_")
            br = "plus" if res[key + "plus"]["chi2"] <= res[key + "minus"]["chi2"] else "minus"
            best = F[key + br]
            hwN = max(5 * best["err"]["piN"], 0.04) if np.isfinite(best["err"]["piN"]) else 0.2
            hwE = max(5 * best["err"]["piE"], 0.04) if np.isfinite(best["err"]["piE"]) else 0.2
            hwN, hwE = min(hwN, 0.6), min(hwE, 0.6)
            gN = best["piN"] + np.linspace(-hwN, hwN, 21)
            gE = best["piE"] + np.linspace(-hwE, hwE, 21)
            C2, FS = profile_piE(t, mag, sig, PN, PE, best, 1 if br == "plus" else -1, blend, gN, gE)
            wide = np.linspace(-0.6, 0.6, 25)
            C2w, FSw = profile_piE(t, mag, sig, PN, PE, best, 1 if br == "plus" else -1, blend, wide, wide)
            C2min = min(np.nanmin(C2), best["chi2"])
            gi, gj = np.meshgrid(gN, gE, indexing="ij")
            A = np.hypot(gi, gj)
            in1 = (C2 - C2min) < 2.30
            in2 = (C2 - C2min) < 6.18
            # 1-D profile in |pi_E|: lower envelope of chi2 in |pi_E| bins over both grids
            Aw = np.hypot(*np.meshgrid(wide, wide, indexing="ij"))
            allA = np.concatenate([A.ravel(), Aw.ravel()]); allC = np.concatenate([C2.ravel(), C2w.ravel()])
            bins = np.linspace(0, max(allA.max(), 0.01), 60)
            env = [(0.5 * (bins[k] + bins[k + 1]), np.nanmin(allC[(allA >= bins[k]) & (allA < bins[k + 1])]))
                   for k in range(len(bins) - 1) if np.any((allA >= bins[k]) & (allA < bins[k + 1]))]
            env = np.array(env)
            ok1 = env[:, 1] - C2min < 1.0
            prof["blend" if blend else "noblend"] = dict(
                branch=br, best_piE_abs=float(np.hypot(best["piN"], best["piE"])),
                formal_err_piN=float(best["err"]["piN"]), formal_err_piE=float(best["err"]["piE"]),
                piN_range_1sigma_2d=[float(gi[in1].min()), float(gi[in1].max())] if in1.any() else None,
                piE_range_1sigma_2d=[float(gj[in1].min()), float(gj[in1].max())] if in1.any() else None,
                piE_abs_1sigma_2d=[float(A[in1].min()), float(A[in1].max())] if in1.any() else None,
                piE_abs_2sigma_2d=[float(A[in2].min()), float(A[in2].max())] if in2.any() else None,
                piE_abs_1sigma_1d_envelope=[float(env[ok1, 0].min()), float(env[ok1, 0].max())] if ok1.any() else None,
                region_touches_local_grid_edge=bool(in2[0, :].any() or in2[-1, :].any() or in2[:, 0].any() or in2[:, -1].any()),
                wide_grid_min_dchi2=float(np.nanmin(C2w) - C2min),
                wide_grid_min_at=[float(wide[np.unravel_index(np.nanargmin(C2w), C2w.shape)[0]]),
                                  float(wide[np.unravel_index(np.nanargmin(C2w), C2w.shape)[1]])],
                dchi2_at_zero_parallax=float(C2w[12, 12] - C2min),
                grid_min_below_best_fit=float(best["chi2"] - np.nanmin(np.concatenate([C2.ravel(), C2w.ravel()]))),
                fs_range_in_1sigma=[float(np.nanmin(FS[in1])), float(np.nanmax(FS[in1]))] if (blend and in1.any()) else None,
                corr_fs_piE_in_2sigma=(float(np.corrcoef(FS[in2], A[in2])[0, 1]) if (blend and in2.sum() > 3) else None))
            np.save(f"{OUT}/profile_{name.replace(' ', '_').replace('#', '')}_{'blend' if blend else 'noblend'}.npy",
                    np.stack([C2, FS, gi, gj]))
        res["piE_profile"] = prof
        res["catalogue"] = dict(level2=dict(tmax=float(pc["tmax"]), u0=float(pc["u0"]), tE=float(pc["tE"]),
                                            piN=float(pc["piN"]), piE=float(pc["piE"]), m0=float(pc["m0"])),
                                level2_chi2dof=float(r0.paczynski2_chi2_dof),
                                level1_fs_g=float(r0.paczynski1_fs_g), level1_fs_g_error=float(r0.paczynski1_fs_g_error))
        allres[name] = res
        json.dump(allres, open(path, "w"), indent=1, default=float)
        # figure
        fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
        ax[0].errorbar(t, mag, sig, fmt="o", ms=3, color="0.3", lw=0.7, label="G (FoV transits)")
        tg = np.linspace(t.min() - 30, t.max() + 30, 4000)
        PNg, PEg = mc.parallax_NE(tg, ra, dec, 1.01)
        for key, col in (("pspl_par_plus", "C0"), ("pspl_par_minus", "C1"), ("pspl_blend_plus", "C2"), ("pspl_blend_minus", "C3")):
            q = F[key]
            ax[0].plot(tg, mc.model_mag(tg, (q["tmax"], q["u0"], q["tE"], q["piN"], q["piE"], q["m0"]), PNg, PEg, q["fs"]),
                       color=col, lw=1, label=f"{key}: chi2/dof {q['chi2'] / q['dof']:.2f}")
        ax[0].plot(tg, mc.model_mag(tg, (pc["tmax"], pc["u0"], pc["tE"], pc["piN"], pc["piE"], pc["m0"]), PNg, PEg),
                   "k:", lw=1, label="catalogue level 2")
        ax[0].invert_yaxis(); ax[0].set_ylabel("G [mag]"); ax[0].legend(fontsize=7)
        ax[0].set_title(f"{name} ({sid}); error floor {floor * 1000:.1f} mmag", fontsize=9)
        q = F["pspl_par_plus" if sgn > 0 else "pspl_par_minus"]
        ax[1].errorbar(t, mag - mc.model_mag(t, (q["tmax"], q["u0"], q["tE"], q["piN"], q["piE"], q["m0"]), PN, PE),
                       sig, fmt="o", ms=3, color="0.3", lw=0.7)
        ax[1].axhline(0, color="k", lw=0.5); ax[1].invert_yaxis()
        ax[1].set_ylabel("resid (best no-blend)"); ax[1].set_xlabel("BJD(TCB) - 2455197.5")
        fig.tight_layout()
        fig.savefig(f"{FIG}/{name.replace(' ', '_').replace('#', '')}_lightcurve.png", dpi=110)
        plt.close(fig)
        print(name, json.dumps({k: (v if not isinstance(v, dict) else {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items() if a != 'err'}) for k, v in res.items() if k != 'piE_profile'}, default=str))
        print("   profile", json.dumps(prof))


if __name__ == "__main__":
    main()

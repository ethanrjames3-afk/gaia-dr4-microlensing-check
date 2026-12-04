"""Level-3-style astrometric refit of the six events from DR4 EPOCH_ASTROMETRY.

Run from the project folder:  python -I scripts/gaia_ml/epoch/refit_astrometry.py
Writes results/gaia_ml/epoch/astrometry.json and figures.
Optional: a photometric parameter file results/gaia_ml/epoch/photometry.json (from
refit_photometry.py) is used for choice (ii) if present.

Frozen recipe (decided on the control and all six reproductions BEFORE any placebo/jackknife):
  per-CCD records -> keep ccd_proc_flags in {0, 8192}, finite position and error > 0;
  per transit: single-pass 3-sigma clip about the median with sigma = 1.4826*MAD;
  >= 5 CCDs left; inverse-variance mean and error; time = mean CCD obs_time_tcb +
  obs_time_bary_corr (BJD(TCB)-2455197.5); scan angle = mean CCD scan_pos_angle;
  parallax factors as supplied per transit (transits without them are dropped).
  Model: doc eq. 15.22 with the heliocentric trajectory of mlcore (P vector rebuilt
  from the archive's parallax_factor_al/ac). t_ref = J2017.5 (affects positions only).
"""
import os, sys, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import loaders as L, fits, mlcore as mc

OUT = "results/gaia_ml/epoch"
FIG = OUT + "/figures"
TREF = 2739.375  # J2017.5 in BJD-2455197.5
K = ['delta_ra_source', 'delta_dec_source', 'varpi_source', 'pmra_source', 'pmdec_source', 'einstein_radius']
EVENTS = [("Gaia19bld", 5860179620698137600), ("DPAC #0826", 4511290951726598656),
          ("DPAC #0866", 4258874624245218304), ("ULENS-073", 4050046339277832832),
          ("ULENS-088", 4043504794840743040), ("ULENS-035", 4040806872563108736)]
RECIPE = dict(clip=3.0, min_ccd=5, flags_ok=(0, 8192), iterative=False, mad_scale=1.0)
RECIPE_ALT = dict(RECIPE, clip=2.5)
NPLACEBO = 400


def ast_dict(tr):
    psi = tr.psi.values
    pal, pac = tr.pAL.values, tr.pAC.values
    return dict(t=tr.t.values, psi=psi, pAL=pal, w=tr.w.values, sig=tr.sig.values,
                PN=np.cos(psi) * pal + np.sin(psi) * pac, PE=np.sin(psi) * pal - np.cos(psi) * pac)


def catalogue(sid):
    v = pd.read_csv("data/gaia_ml/raw/vari_microlensing_dr4.csv")
    return v[v.source_id == sid].iloc[0]


def fitpack(r):
    return dict(theta=float(r["x"][5]), theta_err=float(r["err"][5]), chi2=float(r["chi2"]),
                dof=int(r["dof"]), chi2dof=float(r["chi2dof"]),
                theta_err_rescaled=float(r["err"][5] * np.sqrt(max(1.0, r["chi2dof"]))),
                delta_ra=float(r["x"][0]), delta_dec=float(r["x"][1]),
                varpi=float(r["x"][2]), varpi_err=float(r["err"][2]),
                pmra=float(r["x"][3]), pmra_err=float(r["err"][3]),
                pmdec=float(r["x"][4]), pmdec_err=float(r["err"][4]))


def placebo(a, p, tmax_true, tE, rng, n=NPLACEBO, excl=2.0):
    t = a["t"]
    grid = np.linspace(t.min(), t.max(), 4 * n)
    grid = grid[np.abs(grid - tmax_true) > excl * tE]
    pick = np.sort(rng.choice(grid, size=min(n, grid.size), replace=False))
    th, z = [], []
    for tm in pick:
        r = fits.fit_ast(a, TREF, dict(p, tmax=tm))
        th.append(r["x"][5]); z.append(r["x"][5] / r["err"][5])
    return pick, np.array(th), np.array(z)


def pvals(obs, dist):
    n = dist.size
    return dict(p_greater=float((np.sum(dist >= obs) + 1) / (n + 1)),
                p_abs=float((np.sum(np.abs(dist) >= abs(obs)) + 1) / (n + 1)),
                floor=float(1 / (n + 1)), n=int(n))


def rstd(x):
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def jackknife(a, p, groups):
    out = []
    for gval in np.unique(groups):
        r = fits.fit_ast(a, TREF, p, mask=groups != gval)
        out.append((gval, r["x"][5], r["err"][5]))
    return out


def jk_err(d):
    n = len(d)
    return float(np.sqrt((n - 1) / n * np.sum((d - d.mean()) ** 2)))


def own_phot_params():
    path = OUT + "/photometry.json"
    if not os.path.exists(path):
        return {}
    return json.load(open(path))


def main():
    os.makedirs(FIG, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rng = np.random.default_rng(20261203)
    phot = own_phot_params()
    shapes = {}
    for name, sid in EVENTS:
        r0 = catalogue(sid)
        shapes[sid] = dict(u0=r0.paczynski2_u0, tE=r0.paczynski2_te,
                           piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east)
    results = {}
    for name, sid in EVENTS:
        r0 = catalogue(sid)
        ccd = L.load_ast_ccd(f"data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat")
        tr, drop = L.transits_dpac(ccd, **RECIPE)
        tr_alt, _ = L.transits_dpac(ccd, **RECIPE_ALT)
        a = ast_dict(tr)
        p = dict(tmax=r0.paczynski2_tmax, u0=r0.paczynski2_u0, tE=r0.paczynski2_te,
                 piN=r0.paczynski2_parallax_north, piE=r0.paczynski2_parallax_east)
        pm_ = dict(p, u0=-p["u0"])
        cat = {k: float(r0["paczynski3_" + k]) for k in K}
        cat.update({k + "_error": float(r0["paczynski3_" + k + "_error"]) for k in K})
        cat.update(chi2=float(r0.paczynski3_chi2), chi2dof=float(r0.paczynski3_chi2_dof),
                   n_transits_implied=int(round(r0.paczynski3_chi2 / r0.paczynski3_chi2_dof)) + 6,
                   flag_negative=bool(r0.paczynski3_flag_negative), level2=p,
                   level2_errors=dict(u0=float(r0.paczynski2_u0_error), tE=float(r0.paczynski2_te_error),
                                      tmax=float(r0.paczynski2_tmax_error),
                                      piN=float(r0.paczynski2_parallax_north_error),
                                      piE=float(r0.paczynski2_parallax_east_error)),
                   level2_chi2dof=float(r0.paczynski2_chi2_dof),
                   t0_parallax_raw=float(r0.paczynski2_t0_parallax))
        r5 = fits.fit_ast(a, TREF, theta=False)
        rs = fits.fit_ast(a, TREF, p)
        rm = fits.fit_ast(a, TREF, pm_)
        ra_alt = fits.fit_ast(ast_dict(tr_alt), TREF, p)
        res = dict(name=name, source_id=str(sid), n_transits=int(len(tr)), dropped=drop,
                   n_ccd_total=int(len(ccd)), catalogue=cat,
                   fit5=dict(chi2=r5["chi2"], dof=r5["dof"], chi2dof=r5["chi2dof"],
                             varpi=float(r5["x"][2]), varpi_err=float(r5["err"][2]),
                             pmra=float(r5["x"][3]), pmdec=float(r5["x"][4])),
                   catalogue_branch=fitpack(rs),
                   mirrored_u0_other_params_held=fitpack(rm),
                   delta_chi2_mirrored_minus_stored=float(rm["chi2"] - rs["chi2"]),
                   delta_chi2_5p_minus_stored=float(r5["chi2"] - rs["chi2"]),
                   alt_recipe_clip2p5=dict(n=int(len(tr_alt)), **fitpack(ra_alt)))
        res["reproduction_pull_theta"] = float((rs["x"][5] - cat["einstein_radius"]) / cat["einstein_radius_error"])
        res["reproduction_pulls_all"] = [float((rs["x"][i] - cat[k]) / cat[k + "_error"]) for i, k in enumerate(K)]
        res["reproduction_err_ratio"] = [float(rs["err"][i] / cat[k + "_error"]) for i, k in enumerate(K)]
        obs, obsz = float(rs["x"][5]), float(rs["x"][5] / rs["err"][5])
        # (b1) placebo: shift tmax keeping u0, tE, pi_E (real signal still in the data)
        pick, th, z = placebo(a, p, p["tmax"], p["tE"], rng)
        res["placebo_shift"] = dict(n=int(th.size), excl_window_tE=2.0,
                                    theta_median=float(np.median(th)), theta_std=float(np.std(th)),
                                    theta_robust_std=rstd(th),
                                    theta_q=[float(x) for x in np.percentile(th, [2.5, 16, 50, 84, 97.5])],
                                    z_std=float(np.std(z)), z_robust_std=rstd(z),
                                    p_theta=pvals(obs, th), p_z=pvals(obsz, z),
                                    n_independent_approx=float((a["t"].max() - a["t"].min() - 4 * p["tE"]) / p["tE"]))
        # (b2) other events' shapes at random epochs
        thx, zx = [], []
        for sid2, sh in shapes.items():
            if sid2 == sid:
                continue
            _, t2, z2 = placebo(a, dict(sh, tmax=0.0), p["tmax"], max(p["tE"], sh["tE"]), rng, n=80)
            thx += list(t2); zx += list(z2)
        thx, zx = np.array(thx), np.array(zx)
        res["placebo_other_shapes"] = dict(n=int(thx.size), z_std=float(np.std(zx)), z_robust_std=rstd(zx),
                                           theta_std=float(np.std(thx)), p_z=pvals(obsz, zx),
                                           p_theta=pvals(obs, thx))
        # (b3) signal-subtracted placebo: remove fitted deflection, then shift tmax (null under the model)
        a0 = dict(a, w=a["w"] - rs["A"][:, 5] * rs["x"][5])
        _, th0, z0 = placebo(a0, p, p["tmax"], p["tE"], rng)
        res["placebo_signal_subtracted"] = dict(n=int(th0.size), z_std=float(np.std(z0)), z_robust_std=rstd(z0),
                                                theta_std=float(np.std(th0)), p_z=pvals(obsz, z0),
                                                z_q=[float(x) for x in np.percentile(z0, [2.5, 50, 97.5])])
        # (c) jackknife
        jk = jackknife(a, p, tr.transit_id.values)
        dth = np.array([x[1] for x in jk]) - obs
        imax = int(np.argmax(np.abs(dth)))
        day = np.floor(tr.t.values - 0.5).astype(int)
        # visit = run of transits within 2 days of each other (both FoVs, consecutive scans)
        vg, g = [], 0
        for i in range(len(day)):
            if i and tr.t.values[i] - tr.t.values[i - 1] > 2.0:
                g += 1
            vg.append(g)
        vgroups = np.array(vg)
        jv = jackknife(a, p, vgroups)
        dv = np.array([x[1] for x in jv]) - obs
        iv = int(np.argmax(np.abs(dv)))
        res["jackknife"] = dict(
            leave_one_transit=dict(max_abs_dtheta=float(np.abs(dth).max()),
                                   at_t=float(tr.t.values[imax]), theta_without=float(jk[imax][1]),
                                   jk_std_err=jk_err(dth),
                                   theta_range=[float(min(x[1] for x in jk)), float(max(x[1] for x in jk))]),
            leave_one_visit=dict(n_visits=int(len(jv)), max_abs_dtheta=float(np.abs(dv).max()),
                                 at_t=[float(x) for x in tr.t.values[vgroups == jv[iv][0]]],
                                 theta_without=float(jv[iv][1]), theta_err_without=float(jv[iv][2]),
                                 jk_std_err=jk_err(dv)))
        # defended error = formal x largest of: sqrt(chi2/dof), signal-subtracted placebo z width, jackknife ratio
        f_ = dict(sqrt_chi2dof=float(np.sqrt(max(1.0, rs["chi2dof"]))),
                  placebo_signal_subtracted_z_std=float(max(1.0, np.std(z0))),
                  jackknife_visit_ratio=float(max(1.0, jk_err(dv) / rs["err"][5])))
        cands = {k: float(v * rs["err"][5]) for k, v in f_.items()}
        res["theta_defended"] = obs
        res["theta_err_defended"] = float(max(cands.values()))
        res["theta_err_candidates"] = cands
        res["theta_err_defended_driver"] = max(cands, key=cands.get)
        res["theta_upper95"] = float(obs + 1.645 * res["theta_err_defended"])
        piE = float(np.hypot(p["piN"], p["piE"]))
        res["piE_catalogue"] = piE
        if obs > 0:
            res["mass_catalogue_piE"] = float(obs / (mc.KAPPA * piE))
            res["mass_catalogue_piE_err_theta_only"] = float(res["theta_err_defended"] / (mc.KAPPA * piE))
        res["mass_upper95_catalogue_piE"] = float(res["theta_upper95"] / (mc.KAPPA * piE))
        # diagnostics: scan-angle structure, flags, outliers
        Apsi = np.stack([np.sin(2 * a["psi"]), np.cos(2 * a["psi"]), np.ones_like(a["psi"])], 1)
        x5, C5, _, _ = mc.wls(Apsi, r5["resid"], a["sig"])
        x3, C3, _, _ = mc.wls(Apsi, rs["resid"], a["sig"])
        res["diagnostics"] = dict(
            n_blended_transits=int(tr.blended.sum()), n_multipeak_transits=int(tr.multipeak.sum()),
            n_transits_not_used_by_agis=int((tr.agis_frac == 0).sum()),
            within_transit_chi2_per_dof_median=float(np.median(tr.chi2_in / np.maximum(tr.nccd - 1, 1))),
            n_transits_L3_resid_gt4sigma=int(np.sum(np.abs(rs["resid"] / a["sig"]) > 4)),
            sin2psi_cos2psi_5presid_mas=[float(x5[0]), float(x5[1])],
            sin2psi_cos2psi_5presid_err=[float(np.sqrt(C5[0, 0])), float(np.sqrt(C5[1, 1]))],
            sin2psi_cos2psi_L3resid_mas=[float(x3[0]), float(x3[1])],
            sin2psi_cos2psi_L3resid_err=[float(np.sqrt(C3[0, 0])), float(np.sqrt(C3[1, 1]))])
        m_clean = (~tr.blended.values.astype(bool)) & (~tr.multipeak.values.astype(bool))
        if m_clean.sum() < len(tr):
            rc = fits.fit_ast(a, TREF, p, mask=m_clean)
            rcm = fits.fit_ast(a, TREF, pm_, mask=m_clean)
            res["fit_excluding_blended_multipeak"] = dict(n=int(m_clean.sum()), **fitpack(rc),
                                                          mirrored_theta=float(rcm["x"][5]),
                                                          mirrored_theta_err=float(rcm["err"][5]),
                                                          delta_chi2_mirrored=float(rcm["chi2"] - rc["chi2"]))
        m_out = np.abs(rs["resid"] / a["sig"]) <= 4
        if m_out.sum() < len(tr):
            ro = fits.fit_ast(a, TREF, p, mask=m_out)
            res["fit_excluding_4sigma_outliers"] = dict(n=int(m_out.sum()), **fitpack(ro))
        # (ii) own photometric parameters, if available
        if name in phot:
            own = {}
            for br in ("plus", "minus"):
                q = phot[name].get(f"pspl_par_{br}")
                if q:
                    pq = dict(tmax=q["tmax"], u0=q["u0"], tE=q["tE"], piN=q["piN"], piE=q["piE"])
                    ro = fits.fit_ast(a, TREF, pq)
                    own[br] = fitpack(ro)
            res["own_photometry_fits"] = own
        results[name] = res
        # ------------- figures
        tag = name.replace(" ", "_").replace("#", "")
        fig, ax = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True)
        tt = a["t"]
        ax[0].errorbar(tt, r5["resid"], a["sig"], fmt="o", ms=3, color="0.3", lw=0.8,
                       label="5-parameter fit residual (AL)")
        sh = rs["A"][:, 5] * rs["x"][5]
        A5 = rs["A"][:, :5]
        w = 1 / a["sig"]
        proj = A5 @ np.linalg.lstsq(A5 * w[:, None], sh * w, rcond=None)[0]
        ax[0].plot(tt, sh - proj, "s", ms=5, mfc="none", color="C3",
                   label="fitted deflection, minus its 5-par projection")
        ax[0].axvline(p["tmax"], color="C0", ls=":", lw=1, label="tmax (catalogue)")
        ax[0].set_ylabel("AL residual [mas]")
        ax[0].legend(fontsize=7)
        ax[0].set_title(f"{name} ({sid}): theta_E = {obs:.2f} +/- {rs['err'][5]:.2f} formal, "
                        f"+/- {res['theta_err_defended']:.2f} defended [mas]", fontsize=9)
        ax[1].errorbar(tt, rs["resid"], a["sig"], fmt="o", ms=3, color="C2", lw=0.8)
        ax[1].axhline(0, color="k", lw=0.5)
        ax[1].set_ylabel("5-par + theta_E residual [mas]")
        ax[1].set_xlabel("BJD(TCB) - 2455197.5")
        fig.tight_layout()
        fig.savefig(f"{FIG}/{tag}_astrometry.png", dpi=110)
        plt.close(fig)
        fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
        ax[0].hist(th, bins=40, color="0.6", label="tmax shifted")
        ax[0].hist(th0, bins=40, histtype="step", color="C2", label="signal subtracted, shifted")
        ax[0].axvline(obs, color="C3", label="observed")
        ax[0].set_xlabel("placebo theta_E [mas]")
        ax[0].legend(fontsize=7)
        ax[1].hist(z, bins=40, color="0.6", label="tmax shifted")
        ax[1].hist(z0, bins=40, histtype="step", color="C2", label="signal subtracted")
        ax[1].hist(zx, bins=40, histtype="step", color="C0", label="other events' shapes")
        ax[1].axvline(obsz, color="C3")
        ax[1].set_xlabel("placebo theta_E / formal error")
        ax[1].legend(fontsize=7)
        fig.suptitle(f"{name}: placebo p(z>=obs): shifted {res['placebo_shift']['p_z']['p_greater']:.3f}, "
                     f"subtracted {res['placebo_signal_subtracted']['p_z']['p_greater']:.3f}, "
                     f"other shapes {res['placebo_other_shapes']['p_z']['p_greater']:.3f}", fontsize=9)
        fig.tight_layout()
        fig.savefig(f"{FIG}/{tag}_placebo.png", dpi=110)
        plt.close(fig)
        print(f"{name:11s} N={len(tr):3d} (cat {cat['n_transits_implied']}) theta={obs:6.3f}+-{rs['err'][5]:.3f} "
              f"[cat {cat['einstein_radius']:.3f}+-{cat['einstein_radius_error']:.3f}] pull={res['reproduction_pull_theta']:+.2f} "
              f"chi2dof={rs['chi2dof']:.2f} [cat {cat['chi2dof']:.2f}] mirror th={rm['x'][5]:.3f} dchi2={rm['chi2'] - rs['chi2']:+.1f} "
              f"| p_z shift={res['placebo_shift']['p_z']['p_greater']:.3f} sub={res['placebo_signal_subtracted']['p_z']['p_greater']:.3f} "
              f"(zstd {np.std(z0):.2f}) other={res['placebo_other_shapes']['p_z']['p_greater']:.3f} "
              f"defended err={res['theta_err_defended']:.3f} ({res['theta_err_defended_driver']})", flush=True)
    json.dump(results, open(f"{OUT}/astrometry.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()

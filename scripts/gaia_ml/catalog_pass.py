"""Catalogue pass over gaiadr4.vari_microlensing: lens masses and mass lower limits from the
catalogued Einstein radius (astrometric fit) and microlensing parallax (photometric fit).

All thresholds are read from the frozen rules file (results/gaia_ml/prereg.json, block 'catalogue_pass').
Usage:  python -I scripts/gaia_ml/catalog_pass.py RULES.json TABLE.csv OUT_DIR [ALERT_NAMES.csv]

M = theta_E / (kappa * pi_E),  kappa = 8.144 mas / Msun,  pi_E = hypot(pi_EN, pi_EE).
"""
import os, sys, json
import numpy as np, pandas as pd

KAPPA = 8.144


def robust_width(z):
    z = np.asarray(z, float); z = z[np.isfinite(z)]
    return 1.4826 * np.median(np.abs(z - np.median(z)))


def run(rules, tab, out_dir, names=None, seed=20261203, verbose=True):
    R = rules["catalogue_pass"]
    d = tab.copy()
    n0 = len(d)
    th, sth = d.paczynski3_einstein_radius.to_numpy(float), d.paczynski3_einstein_radius_error.to_numpy(float)
    pn, spn = d.paczynski2_parallax_north.to_numpy(float), d.paczynski2_parallax_north_error.to_numpy(float)
    pe, spe = d.paczynski2_parallax_east.to_numpy(float), d.paczynski2_parallax_east_error.to_numpy(float)
    te = d.paczynski2_te.to_numpy(float)
    fs, sfs = d.paczynski1_fs_g.to_numpy(float), d.paczynski1_fs_g_error.to_numpy(float)
    c2, c3 = d.paczynski2_chi2_dof.to_numpy(float), d.paczynski3_chi2_dof.to_numpy(float)
    varpi, svarpi = d.paczynski3_varpi_source.to_numpy(float), d.paczynski3_varpi_source_error.to_numpy(float)

    chi3 = d.paczynski3_chi2.to_numpy(float) if "paczynski3_chi2" in d else np.ones(n0)
    sfs = np.where(np.isfinite(sfs) & (sfs <= 0), 0.05, sfs)                 # an fs error of exactly zero is treated as 0.05
    failed = (th == 0) & (chi3 == 0)                                         # failed astrometric fits are stored as zeros
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(sth > 1e-6, th / sth, np.nan)
    piE_err_missing = ~(np.isfinite(spn) & np.isfinite(spe) & (spn > 1e-6) & (spe > 1e-6))
    ok_num = np.isfinite(z) & ~failed & np.isfinite(pn) & np.isfinite(pe) & np.isfinite(te) & (te > 0)
    # DPAC event number = rank in increasing level-0 baseline G magnitude
    d["event_no"] = d.paczynski0_g0.rank(method="first").astype(int) if "paczynski0_g0" in d else np.arange(1, n0 + 1)
    problem = d["event_no"].isin(R.get("problem_event_numbers", [])).to_numpy()
    w = robust_width(z[ok_num])
    wz = max(w, 1.0)
    zc = z / wz                                    # theta_E significance in units of the table's own scatter
    c2_lim = max(R["chi2_dof_floor"], np.nanpercentile(c2[ok_num], R["chi2_dof_percentile"]))
    c3_lim = max(R["chi2_dof_floor"], np.nanpercentile(c3[ok_num], R["chi2_dof_percentile"]))
    g_fit = ok_num & (c2 <= c2_lim) & (c3 <= c3_lim)
    # blending gate: level-1 blend factor (fraction of baseline light from the source) consistent with >= fs_min
    g_blend = np.isfinite(fs) & np.isfinite(sfs) & (sfs <= R["fs_err_max"]) & (fs + R["fs_nsigma"] * sfs >= R["fs_min"]) & (fs - R["fs_nsigma"] * sfs <= R["fs_max"])
    g_theta = (th > 0) & (zc >= R["theta_nsigma"])
    murel = np.where(te > 0, th / te * 365.25, np.nan)         # mas / yr
    g_mu = (murel >= R["murel_min_mas_yr"]) & (murel <= R["murel_max_mas_yr"])

    rng = np.random.default_rng(seed)
    nd = R["n_draws"]
    piE = np.hypot(pn, pe)
    spn = np.where(piE_err_missing, np.nan, spn); spe = np.where(piE_err_missing, np.nan, spe)
    spiE = np.where(piE > 0, np.sqrt((pn * spn) ** 2 + (pe * spe) ** 2) / np.where(piE > 0, piE, 1), np.hypot(spn, spe))
    cols = {k: np.full(n0, np.nan) for k in ("m16", "m50", "m84", "m_min95", "piE95", "piL16", "piL50", "piL84")}
    idx = np.where(ok_num)[0]
    m_point = np.where(piE > 0, th / (KAPPA * np.where(piE > 0, piE, 1)), np.nan)
    for i in idx:
        if piE_err_missing[i]:
            continue
        t = rng.normal(th[i], sth[i] * wz, nd)
        a, b = rng.normal(pn[i], spn[i], nd), rng.normal(pe[i], spe[i], nd)
        p = np.hypot(a, b)
        good = t > 0
        if good.sum() > 0.5 * nd:
            m = t[good] / (KAPPA * p[good])
            cols["m16"][i], cols["m50"][i], cols["m84"][i] = np.percentile(m, [16, 50, 84])
        p95 = np.percentile(p, 95)
        cols["piE95"][i] = p95
        t_lo = th[i] - 1.645 * sth[i] * wz
        cols["m_min95"][i] = t_lo / (KAPPA * p95) if t_lo > 0 else np.nan
        vp = rng.normal(varpi[i], svarpi[i], nd) if np.isfinite(varpi[i]) and np.isfinite(svarpi[i]) else np.full(nd, np.nan)
        pl = t * p + vp - R["parallax_zero_point_mas"]
        if np.isfinite(pl).any():
            cols["piL16"][i], cols["piL50"][i], cols["piL84"][i] = np.nanpercentile(pl, [16, 50, 84])
    g_piL = (cols["piL84"] > 0)                                     # lens parallax not excluded as negative
    piE_sig = piE / spiE
    measured = piE_sig >= R["piE_nsigma"]

    d["theta_z"], d["theta_z_scaled"], d["piE"], d["piE_err"], d["piE_sig"], d["murel_mas_yr"] = z, zc, piE, spiE, piE_sig, murel
    for k, v in cols.items():
        d[k] = v
    d["gate_fit"], d["gate_blend"], d["gate_theta"], d["gate_mu"], d["gate_piL"], d["piE_measured"] = g_fit, g_blend, g_theta, g_mu, g_piL, measured
    d["piE_err_missing"], d["dpac_problem_event"], d["failed_fit"], d["m_point"] = piE_err_missing, problem, failed, m_point
    base = ok_num & g_fit & g_blend & g_theta & g_mu & g_piL & ~piE_err_missing & ~problem
    d["pass_all_gates"] = base
    d["heavy_but_piE_err_missing"] = ok_num & g_fit & g_blend & g_theta & g_mu & piE_err_missing & ~problem & (m_point > R["ns_min_msun"])
    bh, ns = R["bh_min_msun"], R["ns_min_msun"]
    tier = np.full(n0, "", dtype=object)
    tier[base & measured & (cols["m16"] > bh)] = "BH-range, mass measured"
    tier[base & ~measured & (cols["m_min95"] > bh)] = "BH-range, lower limit only"
    tier[base & measured & (cols["m16"] > ns) & (cols["m16"] <= bh)] = "NS-range, mass measured"
    tier[base & ~measured & (cols["m_min95"] > ns) & (cols["m_min95"] <= bh)] = "NS-range, lower limit only"
    d["tier"] = tier
    if names is not None:
        d = d.merge(names.groupby("source_id")["name"].agg(lambda s: "/".join(sorted(set(s)))).rename("alert_name"), how="left", left_on="source_id", right_index=True)

    from math import erfc, sqrt
    n_trials = int((ok_num & g_fit & g_blend).sum())
    summ = dict(n_rows=n0, n_numeric_ok=int(ok_num.sum()), theta_z_median=float(np.median(z[ok_num])), theta_z_robust_width=float(w),
                width_used=float(wz), chi2_dof_limits=[float(c2_lim), float(c3_lim)], n_gate_fit=int((ok_num & g_fit).sum()),
                n_gate_blend=int((ok_num & g_fit & g_blend).sum()),
                n_theta_pos=int((ok_num & g_fit & g_blend & g_theta).sum()),
                n_theta_neg_mirror=int((ok_num & g_fit & g_blend & (zc <= -R["theta_nsigma"])).sum()),
                expected_chance_gaussian=float(n_trials * 0.5 * erfc(R["theta_nsigma"] / sqrt(2))),
                n_after_mu=int((ok_num & g_fit & g_blend & g_theta & g_mu).sum()), n_pass_all_gates=int(base.sum()),
                n_piE_measured_among_pass=int((base & measured).sum()), n_failed_fit=int(failed.sum()), n_theta_err_zero=int((sth <= 1e-6).sum()),
                n_piE_err_missing=int(piE_err_missing.sum()), n_theta_negative=int((th < 0).sum()),
                n_heavy_but_piE_err_missing=int(d["heavy_but_piE_err_missing"].sum()), n_problem_events=int(problem.sum()),
                tiers={t: int((tier == t).sum()) for t in sorted(set(tier)) if t})
    os.makedirs(out_dir, exist_ok=True)
    d.to_csv(os.path.join(out_dir, "catalogue_pass_all.csv"), index=False)
    d[d.tier != ""].sort_values("m_min95", ascending=False).to_csv(os.path.join(out_dir, "catalogue_pass_tiered.csv"), index=False)
    json.dump(summ, open(os.path.join(out_dir, "catalogue_pass_summary.json"), "w"), indent=1)
    if verbose:
        print(json.dumps(summ, indent=1))
    return d, summ


if __name__ == "__main__":
    rules = json.load(open(sys.argv[1]))
    tab = pd.read_csv(sys.argv[2])
    names = pd.read_csv(sys.argv[4]) if len(sys.argv) > 4 else None
    run(rules, tab, sys.argv[3], names)

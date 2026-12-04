"""Collect astrometry.json, sensitivity_level2.json, ephemeris_check.json (and photometry.json if it
exists) into results/gaia_ml/epoch/summary.json, one block per event.
Run from project folder after the other scripts: python -I scripts/gaia_ml/epoch/make_summary.py"""
import json, os

D = "results/gaia_ml/epoch"
ast = json.load(open(f"{D}/astrometry.json"))
sens = json.load(open(f"{D}/sensitivity_level2.json"))
eph = json.load(open(f"{D}/ephemeris_check.json"))
phot = json.load(open(f"{D}/photometry.json")) if os.path.exists(f"{D}/photometry.json") else None
mass = json.load(open(f"{D}/mass_own.json")) if os.path.exists(f"{D}/mass_own.json") else {}
ul = json.load(open(f"{D}/upper_limits.json")) if os.path.exists(f"{D}/upper_limits.json") else {}
geo = json.load(open(f"{D}/geo_branches.json")) if os.path.exists(f"{D}/geo_branches.json") else {}
d035 = json.load(open(f"{D}/diag_035.json")) if os.path.exists(f"{D}/diag_035.json") else None
PRED = {"ULENS-073": [1.37, 3.11], "ULENS-088": [1.38, 3.53]}
log = open("data/gaia_ml/epoch/raw/requests.log").read().strip().splitlines()

out = dict(
    status=dict(
        epoch_astrometry="obtained for all six (DataLink data endpoint, DATAMODEL_STANDARD csv)",
        epoch_photometry=("obtained for all six with DATA_STRUCTURE=DATAMODEL_GAIA (csv). DATAMODEL_STANDARD "
                          "returned HTTP 500 (server-side java.lang.IllegalStateException) for csv and votable_plain; "
                          "error bodies kept under data/gaia_ml/epoch/raw/<id>/*.err500.txt" if phot is not None else
                          "NOT obtained"),
        datalink_links_listing="never answered (2 read timeouts, 2 connection errors, one HTTP 500, one killed after 110 s); "
                               "product names taken from the DR4 data model (data/dr4/datamodel/dm.txt)",
        blocked_items=([] if phot is not None else
                       ["1 photometric fits (PSPL+parallax, +/-u0, with/without blend)",
                        "2(ii) astrometric fit with own photometric parameters",
                        "own pi_E errors and pi_E-blend correlation",
                        "light-curve figures",
                        "any mass not based on the unvalidated catalogue pi_E"]),
        n_archive_requests=len(log), request_log="data/gaia_ml/epoch/raw/requests.log"),
    method=dict(
        normal_points=("per-CCD AL centroids with ccd_proc_flags 0 or 8192, finite, err>0; per-transit single-pass "
                       "3-sigma clip about the median with 1.4826*MAD; >=5 CCDs; inverse-variance mean; "
                       "time = mean CCD obs_time_tcb + obs_time_bary_corr; transits without archive parallax factors dropped"),
        model="w = sin(psi) dRA* + cos(psi) dDec + pAL varpi + t_rel(...) + theta_E du_AL; heliocentric trajectory, "
              "u = -(tau phihat + u0 phiperp + pi_E P), P rebuilt from archive parallax_factor_al/ac",
        t_ref="J2017.5 (BJD-2455197.5 = 2739.375); affects positions only",
        defended_error="formal x max(sqrt(chi2/dof), std of signal-subtracted placebo theta/sigma, visit-jackknife/formal)",
        placebo=("(a) tmax shifted to 400 epochs over the data span, |t - tmax| > 2 tE, u0, tE, pi_E kept; "
                 "(b) same after subtracting the fitted deflection (null under the model); "
                 "(c) the other five events' level-2 shapes at 80 random epochs each. p = (k+1)/(n+1)"),
        upper_limit="theta + 1.645 x defended error (Gaussian, one-sided)",
        mass=("M = theta_E / (8.144 mas x |pi_E|). mass_catalogue_piE uses catalogue pi_E (errors often zero). "
              "mass_own uses theta_E refitted with our own level-2 parameters (branch chosen by photometric chi2 + "
              "rescaled astrometric chi2) and |pi_E| from our photometric profile; Monte Carlo, theta<=0 draws excluded "
              "and their fraction reported"),
        photometry=("G-band FoV transits, sigma = 1.0857/g_flux_over_error plus a floor in quadrature set so the best "
                    "blend fit has chi2/dof=1; 5-sigma robust clip; PSPL+heliocentric parallax, observer 1.01 x Earth")),
    events={})

for name, r in ast.items():
    cb = r["catalogue_branch"]
    e = dict(
        source_id=r["source_id"],
        n_transits_used=r["n_transits"], n_transits_catalogue_implied=r["catalogue"]["n_transits_implied"],
        catalogue=dict(theta_E=r["catalogue"]["einstein_radius"], theta_E_err=r["catalogue"]["einstein_radius_error"],
                       chi2dof=r["catalogue"]["chi2dof"], varpi=r["catalogue"]["varpi_source"],
                       pmra=r["catalogue"]["pmra_source"], pmdec=r["catalogue"]["pmdec_source"],
                       flag_negative=r["catalogue"]["flag_negative"], level2=r["catalogue"]["level2"],
                       level2_errors=r["catalogue"]["level2_errors"]),
        reproduction_choice_i=dict(theta_E=cb["theta"], theta_E_err_formal=cb["theta_err"], chi2dof=cb["chi2dof"],
                                   varpi=cb["varpi"], pmra=cb["pmra"], pmdec=cb["pmdec"],
                                   pull_theta=r["reproduction_pull_theta"],
                                   pulls_all_6=r["reproduction_pulls_all"], err_ratio_all_6=r["reproduction_err_ratio"],
                                   alt_recipe_clip2p5=r["alt_recipe_clip2p5"]),
        u0_branches=dict(stored_sign_theta=cb["theta"], mirrored_u0_other_params_held_theta=r["mirrored_u0_other_params_held"]["theta"],
                         mirrored_theta_err=r["mirrored_u0_other_params_held"]["theta_err"],
                         delta_chi2_mirrored_minus_stored=r["delta_chi2_mirrored_minus_stored"],
                         note="mirrored branch = catalogue level-2 parameters with u0 -> -u0; the catalogue does not publish the other branch's own level-2 fit"),
        five_param=r["fit5"], delta_chi2_5p_minus_level3=r["delta_chi2_5p_minus_stored"],
        theta_E_defended=r["theta_defended"], theta_E_err_defended=r["theta_err_defended"],
        theta_E_err_candidates=r["theta_err_candidates"], theta_E_err_driver=r["theta_err_defended_driver"],
        theta_E_rescaled_formal_err=cb["theta_err_rescaled"],
        theta_E_upper95=r["theta_upper95"],
        placebo_tmax_shift=r["placebo_shift"], placebo_signal_subtracted=r["placebo_signal_subtracted"],
        placebo_other_shapes=r["placebo_other_shapes"],
        jackknife=r["jackknife"], diagnostics=r["diagnostics"],
        robustness=dict(excluding_blended_multipeak=r.get("fit_excluding_blended_multipeak"),
                        excluding_4sigma_outliers=r.get("fit_excluding_4sigma_outliers")),
        level2_sensitivity=sens[name], ephemeris_check=eph[name],
        piE_catalogue=r["piE_catalogue"],
        mass_catalogue_piE=r.get("mass_catalogue_piE"),
        mass_catalogue_piE_err_theta_only=r.get("mass_catalogue_piE_err_theta_only"),
        mass_upper95_catalogue_piE=r["mass_upper95_catalogue_piE"],
        photometry_own=None if phot is None else phot.get(name),
        mass_own=mass.get(name),
        upper_limits=ul.get(name),
        geocentric_u0_branches=geo.get(name))
    if name == "ULENS-035" and d035 is not None:
        e["blend_flag_diagnostic"] = d035
    if name in PRED:
        lo, hi = PRED[name]
        e["predicted_theta_range_K24"] = [lo, hi]
        e["upper95_vs_prediction"] = ("below predicted range" if r["theta_upper95"] < lo else "overlaps predicted range")
    out["events"][name] = e

json.dump(out, open(f"{D}/summary.json", "w"), indent=1)
print("wrote", f"{D}/summary.json")

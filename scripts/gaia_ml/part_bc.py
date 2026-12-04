"""Parts B and C of results/gaia_ml/prereg.json.
B: DR4 astrometric Einstein radius vs the PREDICTED Einstein radius of the Kruszynska et al. 2024 dark-lens candidates.
C1: DR4 microlensing events towards the Magellanic Clouds and at high Galactic latitude.
Usage: python -I scripts/gaia_ml/part_bc.py"""
import json, sys
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
R = json.load(open("results/gaia_ml/prereg.json"))
S = json.load(open("results/gaia_ml/catalogue_pass_summary.json"))
d = pd.read_csv("results/gaia_ml/catalogue_pass_all.csv").merge(pd.read_csv("data/gaia_ml/raw/ml_gaia_source.csv"), on="source_id", how="left")
k = pd.read_csv("data/gaia_ml/lit/k24_table4.csv", dtype={"ulens": str})
w = S["width_used"]

def sep_arcsec(ra1, de1, ra2, de2):
    r = np.deg2rad
    return np.rad2deg(np.arccos(np.clip(np.sin(r(de1)) * np.sin(r(de2)) + np.cos(r(de1)) * np.cos(r(de2)) * np.cos(r(ra1 - ra2)), -1, 1))) * 3600

rows = []
for u, g in k.groupby("ulens"):
    lo, hi = (g.thetaE - g.thetaE_lo).min(), (g.thetaE + g.thetaE_hi).max()
    o = dict(ulens=u, ra=g.ra.iloc[0], dec=g.dec.iloc[0], M_pub_lo=(g.M - g.M_lo).min(), M_pub_hi=(g.M + g.M_hi).max(), thetaE_pred_lo=lo, thetaE_pred_hi=hi,
             prob_dark_min=g.prob_dark.min(), prob_dark_max=g.prob_dark.max())
    s = sep_arcsec(o["ra"], o["dec"], d.ra.to_numpy(), d.dec.to_numpy())
    j = int(np.nanargmin(s))
    if not s[j] <= 1.0:
        o.update(verdict="not in DR4 table", sep_arcsec=float(s[j])); rows.append(o); continue
    r = d.iloc[j]
    th, e = r.paczynski3_einstein_radius, r.paczynski3_einstein_radius_error * w
    o.update(sep_arcsec=float(s[j]), source_id=int(r.source_id), event_no=int(r.event_no), alert_name=r.get("alert_name"), G0=r.paczynski0_g0,
             thetaE_dr4=th, thetaE_err_formal=r.paczynski3_einstein_radius_error, thetaE_err_rescaled=e, z_rescaled=r.theta_z_scaled,
             fs_g=r.paczynski1_fs_g, fs_g_err=r.paczynski1_fs_g_error, gate_blend=bool(r.gate_blend), gate_fit=bool(r.gate_fit), chi2_dof_l3=r.paczynski3_chi2_dof,
             piE=r.piE, piE_err_missing=bool(r.piE_err_missing), tE=r.paczynski2_te, m_point=r.m_point)
    if (not np.isfinite(r.theta_z)) or r.failed_fit or (not r.gate_fit) or r.dpac_problem_event:
        v = "no usable DR4 fit"
    elif th + 2 * e < lo:
        v = "below prediction: in tension with a dark unblended lens of the published mass and distance" if r.gate_blend else "below, but blended light dilutes the signal: uninformative"
    elif th - 2 * e > hi:
        v = "above prediction"
    else:
        v = "consistent"
    if np.isfinite(r.theta_z_scaled) and r.theta_z_scaled >= 3 and v != "no usable DR4 fit":
        v += "; astrometric signal present"
    o["verdict"] = v
    rows.append(o)
B = pd.DataFrame(rows)
B.to_csv("results/gaia_ml/partB_k24_vs_dr4.csv", index=False)
print("PART B (rescale factor for theta_E errors: %.2f)" % w)
print(B[["ulens", "event_no", "G0", "M_pub_lo", "M_pub_hi", "thetaE_pred_lo", "thetaE_pred_hi", "thetaE_dr4", "thetaE_err_formal", "thetaE_err_rescaled", "fs_g", "gate_blend", "chi2_dof_l3", "verdict"]].round(2).to_string(index=False))

# controls
ctl = {"Gaia19bld": (0.7650, 0.0038), "Gaia16aye": (3.04, 0.24)}
C = []
for n, (v, e) in ctl.items():
    r = d[d.alert_name == n]
    if len(r):
        r = r.iloc[0]
        C.append(dict(name=n, thetaE_pub=v, thetaE_dr4=r.paczynski3_einstein_radius, err_formal=r.paczynski3_einstein_radius_error,
                      pull_formal=(r.paczynski3_einstein_radius - v) / np.hypot(r.paczynski3_einstein_radius_error, e),
                      pull_rescaled=(r.paczynski3_einstein_radius - v) / np.hypot(r.paczynski3_einstein_radius_error * w, e),
                      ratio=r.paczynski3_einstein_radius / v, fs_g=r.paczynski1_fs_g, chi2_dof_l3=r.paczynski3_chi2_dof))
C = pd.DataFrame(C); C.to_csv("results/gaia_ml/partB_controls.csv", index=False)
print("\nCONTROLS"); print(C.round(3).to_string(index=False))

# C1 sky
lmc = sep_arcsec(80.89, -69.76, d.ra.to_numpy(), d.dec.to_numpy()) / 3600 <= 8.0
smc = sep_arcsec(13.19, -72.83, d.ra.to_numpy(), d.dec.to_numpy()) / 3600 <= 5.0
hi = (np.abs(d.b) > 20) & ~lmc & ~smc
d["region"] = np.where(lmc, "LMC", np.where(smc, "SMC", np.where(hi, "high latitude", "")))
cols = ["event_no", "alert_name", "source_id", "ra", "dec", "l", "b", "region", "paczynski0_g0", "paczynski2_te", "paczynski3_einstein_radius", "paczynski3_einstein_radius_error",
        "theta_z_scaled", "piE", "piE_err_missing", "paczynski1_fs_g", "gate_fit", "gate_blend", "m_point", "tier", "parallax", "parallax_error"]
H = d[d.region != ""][cols].sort_values(["region", "b"])
H.to_csv("results/gaia_ml/partC1_offplane_events.csv", index=False)
out = dict(n_total=int(len(d)), n_LMC=int(lmc.sum()), n_SMC=int(smc.sum()), n_high_latitude=int(hi.sum()),
           n_abs_b_lt_5=int((np.abs(d.b) < 5).sum()), n_abs_b_5_20=int(((np.abs(d.b) >= 5) & (np.abs(d.b) <= 20)).sum()),
           n_offplane_with_theta_signal=int(((d.region != "") & (d.theta_z_scaled >= 3) & d.gate_fit).sum()))
json.dump(out, open("results/gaia_ml/partC1_summary.json", "w"), indent=1)
print("\nPART C1", json.dumps(out)); 
print(H.rename(columns={"paczynski0_g0": "G0", "paczynski2_te": "tE", "paczynski3_einstein_radius": "thE", "paczynski3_einstein_radius_error": "thE_e", "theta_z_scaled": "z_s", "paczynski1_fs_g": "fs"}).drop(columns=["source_id"]).round(3).to_string(index=False))

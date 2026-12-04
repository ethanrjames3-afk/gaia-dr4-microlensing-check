"""Lead's independent re-fit of the DR4 'level 3' Einstein radius from epoch astrometry (separately written from the
worker's code; uses none of it).  Photometric parameters are held at the catalogue level-2 values.
The parallax direction on the sky at each transit is rebuilt from the archive's own along/across-scan parallax
factors (no ephemeris code).  All four sign conventions are tried; the one that reproduces the catalogue value for
the control must then reproduce the other five events too.
Usage: python -I scripts/gaia_ml/lead/lead_epoch_check.py"""
import os, sys, json, csv
import numpy as np, pandas as pd
csv.field_size_limit(10**9)
RAW = "data/gaia_ml/epoch/raw"
T = pd.read_csv("results/gaia_ml/verify_targets.csv")

def arr(s, dtype=float):
    s = (s or "").strip()
    if s == "":
        return np.array([])
    parts = s[1:-1].split(",") if s.startswith("(") else [s]
    out = []
    for x in parts:
        x = x.strip().lower()
        if x == "true":
            out.append(1.0)
        elif x == "false":
            out.append(0.0)
        elif x in ("", "nan", "null"):
            out.append(np.nan)
        else:
            out.append(float(x))
    return np.array(out, dtype=float)

def bc(a, n):
    """broadcast a scalar field to n CCDs"""
    return np.full(n, a[0]) if len(a) == 1 else a

def load(sid):
    rows = []
    with open(os.path.join(RAW, str(sid), "epoch_astrometry.dat"), newline="") as f:
        for r in csv.DictReader(f):
            t = arr(r["obs_time_tcb"]) / 86400e9                      # days since J2010.0 TCB  (= BJD - 2455197.5)
            al, e = arr(r["centroid_pos_al"]), arr(r["centroid_pos_error_al"])
            psi, pal, pac = arr(r["scan_pos_angle"]), arr(r["parallax_factor_al"]), arr(r["parallax_factor_ac"])
            used = arr(r["used_by_agis_al"])
            if len(al) == 0:
                continue
            n = min(len(t), len(al), len(e))
            psi, pal, pac, used = bc(psi, n), bc(pal, n), bc(pac, n), bc(used, n)
            if min(len(psi), len(pal)) < n:
                continue
            ok = np.isfinite(al[:n]) & np.isfinite(e[:n]) & (e[:n] > 0) & np.isfinite(psi[:n]) & np.isfinite(pal[:n])
            if len(used) >= n:
                ok &= used[:n] > 0.5
            if ok.sum() < 2:
                continue
            wgt = 1 / e[:n][ok] ** 2
            m = np.sum(wgt * al[:n][ok]) / wgt.sum()
            sc = np.std(al[:n][ok], ddof=1) / np.sqrt(ok.sum())
            pacv = pac[:n][ok] if len(pac) >= n and np.isfinite(pac[:n][ok]).all() else np.full(ok.sum(), np.nan)
            rows.append(dict(t=t[:n][ok].mean(), w=m, e=max(1 / np.sqrt(wgt.sum()), sc), psi=np.deg2rad(psi[:n][ok].mean()),
                             pal=pal[:n][ok].mean(), pac=np.nanmean(pacv) if np.isfinite(pacv).any() else np.nan, nccd=int(ok.sum()),
                             blended=arr(r["blended"]).sum() if r.get("blended") else 0, multipeak=arr(r["multipeak"]).sum() if r.get("multipeak") else 0))
    return pd.DataFrame(rows).sort_values("t").reset_index(drop=True)

def template(d, u0, tE, t0, piN, piE_, perp_sign, lens_minus_source):
    """Along-scan projection of the centroid shift per unit theta_E."""
    s, c = np.sin(d.psi.to_numpy()), np.cos(d.psi.to_numpy())
    pal, pac = d.pal.to_numpy(), d.pac.to_numpy()
    PE, PN = pal * s - pac * c, pal * c + pac * s                  # parallax-factor vector on the sky (E, N)
    pi = np.hypot(piN, piE_)
    if pi > 0:
        eE, eN = piE_ / pi, piN / pi                                 # unit vector along pi_E (direction of relative motion)
    else:
        eE, eN = 1.0, 0.0
    qE, qN = perp_sign * (-eN), perp_sign * eE                       # perpendicular unit vector
    tau = (d.t.to_numpy() - t0) / tE
    upar = tau + pi * (PE * eE + PN * eN)
    uperp = u0 + pi * (PE * qE + PN * qN)
    uE, uN = upar * eE + uperp * qE, upar * eN + uperp * qN
    u2 = upar ** 2 + uperp ** 2
    sgn = -1.0 if lens_minus_source else 1.0                          # image centroid is displaced AWAY from the lens
    return sgn * (uE * s + uN * c) / (u2 + 2.0)

def fit(d, tmpl, tref):
    s, c = np.sin(d.psi.to_numpy()), np.cos(d.psi.to_numpy())
    dt = (d.t.to_numpy() - tref) / 365.25
    A = np.column_stack([s, c, d.pal.to_numpy(), dt * s, dt * c, tmpl])
    w = 1 / d.e.to_numpy()
    cov = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))
    p = cov @ (A * w[:, None]).T @ (d.w.to_numpy() * w)
    chi2 = float(np.sum(((d.w.to_numpy() - A @ p) * w) ** 2)); dof = len(d) - 6
    return p, np.sqrt(np.diag(cov)), chi2 / dof, len(d)

out = []
for _, r in T.iterrows():
    d = load(r.source_id)
    if not np.isfinite(d.pac).all():
        print(r.what, "no across-scan parallax factors"); continue
    tref = 0.5 * (d.t.min() + d.t.max())
    for ps in (1, -1):
        for lms in (True, False):
            for usign, lab in ((1, "stored u0"), (-1, "mirrored u0")):
                tm = template(d, usign * r.paczynski2_u0, r.paczynski2_te, r.paczynski2_tmax, r.paczynski2_parallax_north, r.paczynski2_parallax_east, ps, lms)
                p, e, c2, n = fit(d, tm, tref)
                out.append(dict(what=r.what, perp_sign=ps, lens_minus_source=lms, u0=lab, n_transits=n, theta=p[5], theta_err=e[5], chi2_dof=c2,
                                varpi=p[2], pmra=p[3], pmdec=p[4], cat_theta=r.paczynski3_einstein_radius, cat_err=r.paczynski3_einstein_radius_error,
                                cat_chi2_dof=r.paczynski3_chi2_dof, cat_varpi=r.paczynski3_varpi_source, cat_pmra=r.paczynski3_pmra_source, cat_pmdec=r.paczynski3_pmdec_source,
                                n_blended=int((d.blended > 0).sum()), n_multipeak=int((d.multipeak > 0).sum())))
O = pd.DataFrame(out); O.to_csv("results/gaia_ml/lead/lead_epoch_check.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
s = O[O.u0 == "stored u0"]
print(s[["what", "perp_sign", "lens_minus_source", "n_transits", "theta", "theta_err", "chi2_dof", "cat_theta", "cat_err", "cat_chi2_dof", "varpi", "cat_varpi", "pmra", "cat_pmra", "pmdec", "cat_pmdec"]].round(3).to_string(index=False))
# which convention reproduces the catalogue for ALL six?
for (ps, lms), g in s.groupby(["perp_sign", "lens_minus_source"]):
    pull = (g.theta - g.cat_theta) / g.cat_err
    print("convention perp %+d lens_minus_source %s : pulls vs catalogue" % (ps, lms), np.round(pull.to_numpy(), 2))

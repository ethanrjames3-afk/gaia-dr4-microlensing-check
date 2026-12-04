"""Extra checks on DPAC #0826 (lead): (1) how strongly the photometry wants a parallax signal at all;
(2) lens distance, would-be brightness of a normal star of that mass, and the lens's transverse motion."""
import json, numpy as np, pandas as pd
from scipy.optimize import least_squares
src = open("scripts/gaia_ml/lead/lead_phot_check.py").read()
src = src[:src.index("out = {}\nfor ev in")]
ns = {"__name__": "x"}; 
import sys; sys.argv = ["x"]
exec(compile(src, "P", "exec"), ns)
load, T, umodel, amp = ns["load"], ns["T"], ns["umodel"], ns["amp"]
r = T[T.event_no == 826].iloc[0]
a = load(r.source_id); s, c = np.sin(a.psi), np.cos(a.psi)
a["PE"], a["PN"] = a.pal * s - a.pac * c, a.pal * c + a.pac * s
ph = pd.read_csv("data/gaia_ml/epoch/raw/%d/epoch_photometry_gaiadm.csv" % r.source_id)
ph = ph[np.isfinite(ph.g_flux) & (ph.g_flux > 0) & (ph.g_flux_error > 0)].sort_values("g_obs_time")
t = ph.g_obs_time.to_numpy(); gap = np.array([np.min(np.abs(a.t.to_numpy() - x)) for x in t]); k = gap < 3
t, F, eF = t[k], ph.g_flux.to_numpy()[k], ph.g_flux_error.to_numpy()[k]; eF = np.hypot(eF, 0.005 * F)
PE, PN = np.interp(t, a.t, a.PE), np.interp(t, a.t, a.PN)
def res_nopar(p):
    u2 = ((t - p[0]) / p[2]) ** 2 + p[1] ** 2
    return (p[3] * amp(u2) - F) / eF
best = min((least_squares(res_nopar, [r.paczynski2_tmax + d, u, te, np.median(F)], x_scale=[10, 0.1, 30, np.median(F)]) for d in (-10, 0, 10) for u in (0.4, 0.7, 1.0) for te in (60, 100, 150)), key=lambda f: f.cost)
def res_par(p):
    up, uq, _ = umodel(t, PE, PN, p[0], p[1], p[2], p[3], p[4]); return (p[5] * amp(up ** 2 + uq ** 2) - F) / eF
fp = min((least_squares(res_par, [r.paczynski2_tmax, sg * 0.69, r.paczynski2_te, a0, b0, np.median(F)], x_scale=[10, 0.1, 30, 0.05, 0.05, np.median(F)]) for sg in (1, -1) for a0, b0 in ((0.02, -0.1), (0.0, 0.0), (0.1, 0.1))), key=lambda f: f.cost)
out = dict(n=int(len(t)), chi2_no_parallax=float(2 * best.cost), chi2_with_parallax=float(2 * fp.cost), delta_chi2=float(2 * best.cost - 2 * fp.cost),
           no_parallax=dict(t0=float(best.x[0]), u0=float(best.x[1]), tE=float(best.x[2])), peak_amplification=float(amp(np.array([fp.x[1] ** 2]))[0]))
# geometry / kinematics from the lead's joint numbers
J = json.load(open("results/gaia_ml/lead/lead_phot_check.json"))["826"]
g = pd.read_csv("data/gaia_ml/raw/ml_gaia_source.csv"); gs = g[g.source_id == r.source_id].iloc[0]
rng = np.random.default_rng(3); n = 20000
f = J["fits"]["u0-_noblend"]
piN, piE_ = rng.normal(f["piN"], f["piN_err"], n), rng.normal(f["piE"], f["piE_err"], n); pi = np.hypot(piN, piE_)
th = rng.normal(np.mean(J["joint"]["theta_16_50_84"][1:2]), 0.5 * (J["joint"]["theta_16_50_84"][2] - J["joint"]["theta_16_50_84"][0]), n)
vs = rng.normal(r.paczynski3_varpi_source + 0.04, 0.10, n)
piL = th * pi + vs; ok = (piL > 0) & (th > 0)
DL = 1 / piL[ok]; M = th[ok] / (8.144 * pi[ok])
mu = th[ok] / f["tE"] * 365.25
muLE = r.paczynski3_pmra_source + mu * piE_[ok] / pi[ok]; muLN = r.paczynski3_pmdec_source + mu * piN[ok] / pi[ok]
# expected proper motion of a disk object on a circular orbit at (l, b, D): flat curve 233 km/s, R0 8.2 kpc, solar motion (11.1, 245.24, 7.25)
l, b = np.deg2rad(gs.l), np.deg2rad(gs.b)
R0, V0 = 8.2, 233.0
x = R0 - DL * np.cos(b) * np.cos(l); y = -DL * np.cos(b) * np.sin(l); Rg = np.hypot(x, y)
# galactocentric velocity of circular orbit (clockwise seen from north): v = V0 * (y/R, -x/R, 0) in (x toward GC-from-Sun axis) ; use heliocentric UVW (U to GC, V rotation, W north)
phi = np.arctan2(DL * np.cos(b) * np.sin(l), R0 - DL * np.cos(b) * np.cos(l))
U_obj = V0 * np.sin(phi); V_obj = V0 * np.cos(phi); W_obj = 0.0
dU, dV, dW = U_obj - 11.1, V_obj - 245.24, W_obj - 7.25
vl = -dU * np.sin(l) + dV * np.cos(l); vb = -(dU * np.cos(l) + dV * np.sin(l)) * np.sin(b) + dW * np.cos(b)
# lens proper motion in (l, b): rotate (E, N) by the angle between celestial and Galactic north at this position
ra, dec = np.deg2rad(gs.ra), np.deg2rad(gs.dec); ragp, decgp = np.deg2rad(192.85948), np.deg2rad(27.12825)
C1 = np.sin(decgp) * np.cos(dec) - np.cos(decgp) * np.sin(dec) * np.cos(ra - ragp); C2 = np.cos(decgp) * np.sin(ra - ragp); cb = np.hypot(C1, C2)
mul = (C1 * muLE + C2 * muLN) / cb; mub = (-C2 * muLE + C1 * muLN) / cb
vpl, vpb = 4.74047 * mul * DL - vl, 4.74047 * mub * DL - vb
vpec = np.hypot(vpl, vpb); vhel = 4.74047 * np.hypot(muLE, muLN) * DL
pc = lambda q: [float(v) for v in np.percentile(q, [16, 50, 84])]
MG = lambda m: 4.8 - 8.5 * np.log10(m) if m < 2 else (4.8 - 8.5 * np.log10(2) - 5.5 * np.log10(m / 2))     # rough main-sequence M_G(mass)
out.update(l=float(gs.l), b=float(gs.b), G_baseline=float(r.paczynski0_g0), bp_rp=float(gs.bp_rp), frac_valid=float(ok.mean()), DL_kpc=pc(DL), mass=pc(M), mu_rel_mas_yr=pc(mu),
           mu_lens_E_N=[float(np.median(muLE)), float(np.median(muLN))], v_transverse_heliocentric_kms=pc(vhel), v_relative_to_circular_disk_orbit_kms=pc(vpec),
           G_of_main_sequence_star_no_extinction={"%.1f Msun" % m: float(MG(m) + 5 * np.log10(np.median(DL) * 100)) for m in (1.0, 3.8, 5.0)})
json.dump(out, open("results/gaia_ml/lead/lead_826_extra.json", "w"), indent=1); print(json.dumps(out, indent=1))

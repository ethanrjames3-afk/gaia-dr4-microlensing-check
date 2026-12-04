import sys, numpy as np, pandas as pd, csv
sys.path.insert(0, "scripts/gaia_ml/lead")
import importlib.util
spec = importlib.util.spec_from_file_location("L", "scripts/gaia_ml/lead/lead_epoch_check.py")
src = open("scripts/gaia_ml/lead/lead_epoch_check.py").read()
src = src[:src.index("for _, r in T.iterrows")].rsplit("out = []", 1)[0]
ns = {}; exec(compile(src, "L", "exec"), ns)
load, template, fit, T = ns["load"], ns["template"], ns["fit"], ns["T"]
r = T[T.event_no == 18].iloc[0]
d = load(r.source_id)
print(d.describe().round(3).to_string())
tref = 0.5 * (d.t.min() + d.t.max())
tm = template(d, r.paczynski2_u0, r.paczynski2_te, r.paczynski2_tmax, r.paczynski2_parallax_north, r.paczynski2_parallax_east, -1, True)
p, e, c2, n = fit(d, tm, tref)
s, c = np.sin(d.psi), np.cos(d.psi); dt = (d.t - tref) / 365.25
res = d.w - (p[0]*s + p[1]*c + p[2]*d.pal + p[3]*dt*s + p[4]*dt*c + p[5]*tm)
d["res"] = res; d["z"] = res / d.e
print(d[["t", "w", "e", "nccd", "pal", "res", "z"]].round(3).to_string())
rows = list(csv.DictReader(open("data/gaia_ml/epoch/raw/%d/epoch_astrometry.dat" % r.source_id, newline="")))
print(sorted(set((x["ra0"], x["dec0"]) for x in rows))[:5], len(set((x["ra0"], x["dec0"]) for x in rows)))
print({k: rows[40][k][:120] for k in ("agis_source_excess_noise", "ipd_error_al", "gates", "g_mag", "colour_factor_al", "nu_eff_used_in_astrometry", "transit_proc_flags", "ccd_proc_flags", "mu")})

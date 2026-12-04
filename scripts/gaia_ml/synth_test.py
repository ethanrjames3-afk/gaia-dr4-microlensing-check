"""Planted-case test of catalog_pass.py on made-up rows (no real catalogue values)."""
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import catalog_pass as C
rules = dict(catalogue_pass=dict(problem_event_numbers=[], chi2_dof_floor=3.0, chi2_dof_percentile=90, fs_err_max=0.3, fs_nsigma=2.0, fs_min=0.8, fs_max=1.2,
                                 theta_nsigma=3.0, murel_min_mas_yr=0.3, murel_max_mas_yr=30.0, n_draws=20000, piE_nsigma=3.0,
                                 parallax_zero_point_mas=-0.04, bh_min_msun=3.0, ns_min_msun=1.4))
rng = np.random.default_rng(1)
n = 1000
t = pd.DataFrame(dict(source_id=np.arange(n), paczynski3_einstein_radius_error=rng.uniform(0.1, 0.6, n)))
t["paczynski3_einstein_radius"] = rng.normal(0, 1.3, n) * t.paczynski3_einstein_radius_error      # pure noise, errors underestimated by 1.3
t["paczynski2_parallax_north"] = rng.normal(0, 0.1, n); t["paczynski2_parallax_north_error"] = 0.1
t["paczynski2_parallax_east"] = rng.normal(0, 0.1, n); t["paczynski2_parallax_east_error"] = 0.1
t["paczynski2_te"] = rng.uniform(20, 200, n); t["paczynski1_fs_g"] = rng.uniform(0.3, 1.1, n); t["paczynski1_fs_g_error"] = 0.05
t["paczynski2_chi2_dof"] = rng.uniform(0.8, 2, n); t["paczynski3_chi2_dof"] = rng.uniform(0.8, 2, n)
t["paczynski3_varpi_source"] = rng.normal(0.12, 0.05, n); t["paczynski3_varpi_source_error"] = 0.05
def plant(i, th, sth, pn, pe, sp, te, fs=1.0):
    t.loc[i, ["paczynski3_einstein_radius", "paczynski3_einstein_radius_error", "paczynski2_parallax_north", "paczynski2_parallax_east",
              "paczynski2_parallax_north_error", "paczynski2_parallax_east_error", "paczynski2_te", "paczynski1_fs_g"]] = [th, sth, pn, pe, sp, sp, te, fs]
plant(0, 3.0, 0.2, 0.03, 0.04, 0.005, 250)      # 7.4 Msun, measured             -> BH-range, mass measured
plant(1, 3.0, 0.2, 0.01, 0.01, 0.02, 250)       # pi_E undetected, small         -> BH-range, lower limit only
plant(2, 1.0, 0.1, 0.06, 0.04, 0.005, 120)      # 1.7 Msun                       -> NS-range, mass measured
plant(3, 0.7, 0.05, 0.3, 0.2, 0.02, 60)         # 0.24 Msun                      -> no tier
plant(4, 3.0, 0.2, 0.03, 0.04, 0.005, 250, 0.3) # heavy but strongly blended     -> fails blend gate
plant(5, 3.0, 0.2, 0.03, 0.04, 0.005, 5)        # mu_rel 219 mas/yr              -> fails mu gate
d, s = C.run(rules, t, os.path.join(os.environ.get("TMPOUT", "."), "synth_out"), verbose=False)
print("robust width %.2f (planted 1.3); noise rows tiered: %d; chance expected %.1f; mirror %d" % (
    s["theta_z_robust_width"], int((d.tier[6:] != "").sum()), s["expected_chance_gaussian"], s["n_theta_neg_mirror"]))
for i in range(6):
    r = d.iloc[i]
    print(i, repr(r.tier), "m16 %.2f m50 %.2f m84 %.2f  m_min95 %.2f  gates fit %d blend %d theta %d mu %d piL %d measured %d" % (
        r.m16, r.m50, r.m84, r.m_min95, r.gate_fit, r.gate_blend, r.gate_theta, r.gate_mu, r.gate_piL, r.piE_measured))

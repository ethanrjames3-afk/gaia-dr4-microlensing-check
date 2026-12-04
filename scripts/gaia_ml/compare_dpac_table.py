"""Compare the Gaia consortium's published table of 192 lens masses (ancillary file of arXiv:2612.04044) with the
archive values and with our catalogue pass.  Added after the first release, so it is outside the rules fixed in advance.
Get the table first:  https://arxiv.org/src/2612.04044v1/anc/GaiaDR4_microlensing_mass_measurements.csv
                      -> data/gaia_ml/dpac_anc/GaiaDR4_microlensing_mass_measurements.csv   (not redistributed here)
Usage: python -I scripts/gaia_ml/compare_dpac_table.py"""
import json, numpy as np, pandas as pd
m = pd.read_csv("data/gaia_ml/dpac_anc/GaiaDR4_microlensing_mass_measurements.csv")
d = pd.read_csv("results/gaia_ml/catalogue_pass_all.csv")
w = json.load(open("results/gaia_ml/catalogue_pass_summary.json"))["width_used"]
j = m.merge(d, on="source_id", how="left")
j["no"] = j.ulens_name.str[-4:].astype(int)
mm = j.lens_mass_median_msun
pe = 0.5 * (j.pi_e_error_minus + j.pi_e_error_plus)
z = j.theta_e_mas / j.theta_e_error_mas
n0, e0 = j.paczynski2_parallax_north_error <= 1e-6, j.paczynski2_parallax_east_error <= 1e-6
cls = np.where(mm >= 3, "BH", np.where(mm >= 1.4, "NS", np.where(mm < 0.075, "BD", "other")))
strict = (z >= 3 * w) & j.gate_blend & j.gate_fit & ~j.dpac_problem_event & ~n0 & ~e0 & (j.pi_e_median / pe.replace(0, np.nan) >= 3)
def block(s):
    return dict(n=int(s.sum()), piE_error_zero_in_dpac_table=int((pe[s] < 1e-4).sum()), archive_both_piE_errors_zero=int((n0 & e0)[s].sum()),
                archive_one_piE_error_zero=int((n0 ^ e0)[s].sum()), archive_neither_zero=int((~n0 & ~e0)[s].sum()),
                thetaE_below_2_stated_sigma=int((z[s] < 2).sum()), thetaE_below_3_stated_sigma=int((z[s] < 3).sum()),
                thetaE_at_least_3_rescaled_sigma=int((z[s] >= 3 * w).sum()), fail_our_blend_gate=int((~j.gate_blend[s]).sum()),
                pass_strict_set=int(strict[s].sum()))
out = dict(n_rows=int(len(m)), all_matched_to_archive=bool(j.event_no.notna().all()), numbering_matches=bool((j.no == j.event_no).all()),
           thetaE_max_abs_diff_vs_archive=float((j.theta_e_mas - j.paczynski3_einstein_radius).abs().max()),
           mass_median_over_our_point_estimate=[float(x) for x in np.percentile(mm / j.m_point, [5, 50, 95])],
           strict_set_definition="theta_E at >= 3 rescaled sigma, our blend and fit gates passed, not a DPAC problem event, both archive pi_E errors non-zero, pi_E at >= 3 of DPAC's own sigma",
           all_192=block(pd.Series(True, index=j.index)), **{k: block(pd.Series(cls == k, index=j.index)) for k in ("BH", "NS", "BD")})
s = j[strict][["no", "source_id", "lens_mass_median_msun", "lens_mass_error_minus_msun", "lens_mass_error_plus_msun", "theta_e_mas", "theta_e_error_mas", "pi_e_median", "pi_e_error_minus", "pi_e_error_plus", "paczynski1_fs_g", "paczynski3_chi2_dof"]]
out["strict_set"] = s.round(4).to_dict("records")
# the consortium's own posterior columns are not copied into the output: join on source_id with their file to get them
t = j[["no", "source_id", "paczynski2_parallax_north_error", "paczynski2_parallax_east_error", "paczynski1_fs_g", "gate_blend", "gate_fit", "theta_z_scaled"]].copy()
t["dpac_piE_error_is_zero"] = (pe < 1e-4).to_numpy()
t.insert(2, "dpac_class", cls); t["theta_over_stated_error"] = z; t["in_strict_set"] = strict
t.to_csv("results/gaia_ml/partA_dpac_mass_table_comparison.csv", index=False)
json.dump(out, open("results/gaia_ml/partA_dpac_mass_table_summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "strict_set"}, indent=1)); print(s.round(3).to_string(index=False))

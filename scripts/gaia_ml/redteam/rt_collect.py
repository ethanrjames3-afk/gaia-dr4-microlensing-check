"""Collect all red-team outputs into results/gaia_ml/redteam/redteam.json (curves dropped)."""
import sys, json, os
sys.path.insert(0, '.')
from rt_core import OUT, EVENT, CONTROL


def L(n):
    p = os.path.join(OUT, n)
    return json.load(open(p)) if os.path.exists(p) else None


def strip(d, drop=('env', 'curves', 'dchi2_raw', 'dchi2_after_removing_signal', 't0', 'phi_deg', 'u0pos', 'u0neg')):
    if isinstance(d, dict):
        return {k: strip(v, drop) for k, v in d.items() if not (k in drop and isinstance(v, list) and len(v) > 20)}
    if isinstance(d, list):
        return [strip(x, drop) for x in d]
    return d


R = dict(event=EVENT, control_sid=CONTROL,
         conventions=dict(time='days since J2010.0 (TCB)', ephemeris='low-precision solar ephemeris x1.01 (L2), checked vs parallax_factor_al: rms 0.004',
                          piE_vector='(north,east), parallel to mu_rel(lens-source); geocentric frame at t0par = paczynski0_tmax',
                          catalogue_check=L('catconv.json')),
         phot_event=strip(L(f'phot_{EVENT}.json')), phot_extra=L('phot_extra.json'), astro_event=strip(L(f'astro_{EVENT}.json')),
         joint_event=None, phot_control=strip(L(f'phot_{CONTROL}.json')), astro_control=strip(L(f'astro_{CONTROL}.json')),
         control=L('control.json'), visibility=L('visibility.json'))
J = L(f'joint_{EVENT}.json')
if J:
    R['joint_event'] = dict(astro_jitters=J['astro_jitters'], summaries={k: v['summary'] for k, v in J['runs'].items()})
J2 = L(f'joint_{EVENT}_blend200.json')
if J2:
    R['joint_event_blend_offset_le_200mas'] = {k: v['summary'] for k, v in J2['runs'].items()}
J3 = L(f'joint_{EVENT}_blend50.json')
if J3:
    R['joint_event_blend_offset_le_50mas'] = {k: v['summary'] for k, v in J3['runs'].items()}
R['blend_diag_free_offset'] = L('blend_diag.json')
R['scan_angle_terms'] = L('scanterm.json')
R['blend_diag_bounded_offset'] = L('blend_diag2.json')
R['notes'] = dict(
    control_mcmc='MCMC acceptance was 0 for the control (step sizes too large for u0~0.007); control phot-propagation entries are invalid; control phot variations done by refits instead',
    control_gmag='astrometry g_mag column is a constant per source, so the G>X drops for the control are vacuous; nearest astrometric transits to the control peak are at -11.9 d and +37.5 d',
    blend_profiles='in joint fs03_1 runs fs is set to its photometric optimum at each trajectory (not jointly optimised with astrometry), so blend-branch chi2 values are upper bounds; flux-weighted photocentre model valid only for offsets well inside the AL line-spread width (~100 mas assumed, not verified here)',
    mcmc_event='event MCMC acceptance ~3%; the joint profile likelihood, not the MCMC +-0.21, is the defensible propagation',
    flag_negative='not defined in any local file; prereg.json states the DPAC flag_negative rule favours positive theta_E (interpretation unverified)',
    u0_relabel_fix='phi_best_astrometric/phi_allowed/astrometry_only regenerated after fixing an erroneous u0-label flip when theta<0',
    blend_fs1_unrelated_chi2='astro_event.blend_consistent at fs=1.0 is fine after fix (photocentre columns dropped when fs=1)')
json.dump(R, open(os.path.join(OUT, 'redteam.json'), 'w'), indent=1, default=float)
print('written', os.path.join(OUT, 'redteam.json'), os.path.getsize(os.path.join(OUT, 'redteam.json')))

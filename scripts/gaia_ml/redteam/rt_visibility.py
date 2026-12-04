"""Would a main-sequence lens of the inferred mass be visible? Stated assumptions in output."""
import sys, json
sys.path.insert(0, '.')
from rt_core import *

AS = json.load(open(os.path.join(OUT, f'astro_{EVENT}.json')))
PH = json.load(open(os.path.join(OUT, f'phot_{EVENT}.json')))
JO = json.load(open(os.path.join(OUT, f'joint_{EVENT}.json')))
G_base = 18.51
G_limit = G_base + 2.5  # lens must contribute < 10% of baseline flux -> fainter than G_base + 2.5
# Assumed main-sequence absolute G magnitudes (approx. from Pecaut & Mamajek 2013 V mags,
# G ~ V for A/B stars, G ~ V - 0.1..0.2 for G/K): stated as assumptions, +-0.3 mag
MG = {1.0: 4.6, 1.4: 3.0, 2.0: 1.7, 3.0: 0.3, 5.0: -1.0, 7.0: -1.8}
src_par = AS['error_models'][AS['best_branch']]['ccd_quoted']  # placeholder for structure
ad_par = None
# source parallax from our own fit (5-par + thetaE), best branch, per-CCD quoted
import importlib
from rt_astro import astro_data, fit_thetaE, traj_from
_, m = load_astrometry(EVENT)
ad, _ = astro_data(EVENT, 'ccd')
P = np.array(AS['phot_best'])
uE, uN = traj_from(P, ad['t'], m['ra0'], m['dec0'], PH['t0par'])
r = fit_thetaE(ad, uE, uN)
pis, pis_e = float(r['par'][2]), float(r['parerr'][2])
out = dict(assumptions=dict(G_base=G_base, G_limit_10pct=G_limit, MG_main_sequence=MG,
                            note='lens parallax = thetaE*piE + source parallax; extinction to lens <= extinction to source; A_G/E(BP-RP)=1.9'),
           source_parallax=pis, source_parallax_err=pis_e)
cases = []
th = AS['error_models'][AS['best_branch']]['ccd_quoted']['thetaE']
piE = PH['fits']['fs1']['par'][AS['best_branch']]['piE']
tE = PH['fits']['fs1']['par'][AS['best_branch']]['p'][2]
for label, th_, pie_ in [('best', th, piE)] + [(f'M={Mx}', None, None) for Mx in (1.4, 3.0, 5.0)]:
    if th_ is None:
        # take joint profile point at that mass (quoted errors, fs1, best branch)
        cv = JO['runs']['astro=transit_quoted|phot=quoted|fs1']['curves'][AS['best_branch']]
        Ms = np.array([c['M'] for c in cv]); j = np.argmin(np.abs(np.log(Ms) - np.log(float(label[2:]))))
        th_, pie_ = cv[j]['thetaE'], cv[j]['piE']
    M = th_ / (KAPPA * pie_)
    pirel = th_ * pie_
    for pS in (pis - pis_e, pis, pis + pis_e, 0.15):
        piL = pirel + pS
        D = 1.0 / piL  # kpc
        DM = 5 * np.log10(D * 1000 / 10)
        rec = dict(case=label, thetaE=th_, piE=pie_, M=M, pi_rel=pirel, pi_S=pS, pi_L=piL, D_L_kpc=D, DM=DM,
                   mu_rel_masyr=th_ / tE * 365.25, v_rel_kms=4.74 * th_ / tE * 365.25 * D)
        for Mx, mg in MG.items():
            rec[f'G_unextincted_MS_{Mx}'] = mg + DM
            rec[f'A_G_needed_to_hide_{Mx}'] = G_limit - (mg + DM)
        cases.append(rec)
out['cases'] = cases
# extinction bound from colour: BP-RP observed 1.68 (catalogue baseline); intrinsic colour assumptions
obs = 1.68
out['extinction_bound'] = {f'(BP-RP)0={c0}': dict(E=obs - c0, A_G_max=1.9 * (obs - c0)) for c0 in (0.5, 0.8, 1.0, 1.2)}
out['geometry'] = dict(b_deg=8.83, height_pc_at_DL=[float(c['D_L_kpc'] * 1000 * np.sin(np.deg2rad(8.83))) for c in cases[:4]])
json.dump(out, open(os.path.join(OUT, 'visibility.json'), 'w'), indent=1, default=float)
for c in cases:
    print({k: round(v, 2) if isinstance(v, float) else v for k, v in c.items() if not k.startswith('G_unext')})
print(out['extinction_bound'], out['geometry'], 'piS', pis, pis_e)

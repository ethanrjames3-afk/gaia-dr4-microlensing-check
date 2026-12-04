"""Control event Gaia19bld (5860179620698137600): theta_E vs published ~0.76 mas under variations."""
import sys, json
sys.path.insert(0, '.')
from rt_phot import *
from rt_astro import *

sid = CONTROL
cat = load_cat(sid); a, m = load_astrometry(sid)
RA, DEC = m['ra0'], m['dec0']
PH = json.load(open(os.path.join(OUT, f'phot_{sid}.json')))
T0PAR = PH['t0par']
out = {}
br = {k: np.array(v['p']) for k, v in PH['fits']['fs1']['par'].items()}
P = br[min(br, key=lambda k: PH['fits']['fs1']['par'][k]['chi2'])]
gm = a.groupby('transit').gmag.first()


def th(ad, p):
    uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR)
    r = fit_thetaE(ad, uE, uN)
    return dict(thetaE=float(r['thetaE']), sig=float(r['sig']), dchi2=float(r['dchi2']), chi2=float(r['chi2']), n=int(r['n']))

ad, _ = astro_data(sid, 'ccd')
out['base'] = th(ad, P)
tr_t = a.groupby('transit').t.mean()
# transits sorted by distance to peak
out['peak_transits'] = [dict(transit=int(k), dt=float(tr_t[k] - P[0]), gmag=float(gm[k])) for k in tr_t.index[np.argsort(np.abs(tr_t.values - P[0]))[:12]]]
drops = {}
for gl in (11, 12, 13, 14):
    keep = gm.index[gm.values > gl]
    drops[f'G>{gl}'] = th(astro_data(sid, 'ccd', keep_transits=keep)[0], P)
for w in (2, 5, 10, 20, 40, 80):
    keep = tr_t.index[np.abs(tr_t.values - P[0]) > w]
    drops[f'|t-t0|>{w}d'] = th(astro_data(sid, 'ccd', keep_transits=keep)[0], P)
out['drops'] = drops

# photometric parameter variations: refit photometry excluding peak window, fs free, G+BP+RP
dG, _ = phot_data(sid, ('g',))
var = {}
for w in (0, 2, 5, 10):
    b = dG[0]; ok = np.abs(b['t'] - P[0]) > w
    dd = [dict((k, (v[ok] if isinstance(v, np.ndarray) else v)) for k, v in b.items())]
    for fsn, fs in (('fs1', 1.0), ('fsfree', 'free')):
        Mp = PhotModel(dd, RA, DEC, T0PAR, parallax=True, fs=fs)
        if fs == 'free':
            Mp.fsbounds = (0.05, 1.2)
        sols = multistart(Mp, cat)
        for c, p in sols[:2]:
            r_, l = Mp.resid(p, True)
            fsv = l[0][0] / (l[0][0] + l[0][1]) if fs == 'free' else 1.0
            rec = dict(phot_chi2=c, n=len(dd[0]['t']), u0=float(p[1]), tE=float(p[2]), piE=float(np.hypot(p[3], p[4])), fs=float(fsv))
            rec.update(th(ad, p))
            # blended source with unrelated blend: dilute
            if fs == 'free' and fsv < 0.999:
                uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR); u2 = uE ** 2 + uN ** 2; A = magnif(np.sqrt(u2)); den = fsv * A + 1 - fsv
                s_, c_ = np.sin(ad['psi']), np.cos(ad['psi'])
                tmpl = fsv * A / den * (uE * s_ + uN * c_) / (u2 + 2); h = fsv * A / den
                X = np.column_stack([design(ad), tmpl, h * s_, h * c_]); bb, C, chi, _ = wls(X, ad['w'], ad['e'])
                rec['thetaE_diluted_unrelated_blend'] = float(bb[5]); rec['sig_diluted'] = float(np.sqrt(C[5, 5]))
                # lens-light blend
                lE = (fsv * A * uE / (u2 + 2) - (1 - fsv) * uE) / den; lN = (fsv * A * uN / (u2 + 2) - (1 - fsv) * uN) / den
                X2 = np.column_stack([design(ad), lE * s_ + lN * c_]); b2, C2, chi2b, _ = wls(X2, ad['w'], ad['e'])
                rec['thetaE_lens_light'] = float(b2[5])
            var[f'excl{w}d_{fsn}_u0{"pos" if p[1] > 0 else "neg"}'] = rec
out['phot_variations'] = var
# combined: drop |t-t0|<10 d astrometry, photometry excl 5 d, fs free
# luminous lens test: fixed fs values with lens-light blend
ll = {}
for fs in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5):
    Mp = PhotModel(dG, RA, DEC, T0PAR, parallax=True, fs=fs)
    c, p = multistart(Mp, cat)[0]
    uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR); u2 = uE ** 2 + uN ** 2; A = magnif(np.sqrt(u2)); den = fs * A + 1 - fs
    s_, c_ = np.sin(ad['psi']), np.cos(ad['psi'])
    lE = (fs * A * uE / (u2 + 2) - (1 - fs) * uE) / den; lN = (fs * A * uN / (u2 + 2) - (1 - fs) * uN) / den
    X2 = np.column_stack([design(ad), lE * s_ + lN * c_]); b2, C2, chi2b, _ = wls(X2, ad['w'], ad['e'])
    tmpl = fs * A / den * (uE * s_ + uN * c_) / (u2 + 2); h = fs * A / den
    if fs < 1:
        X = np.column_stack([design(ad), tmpl, h * s_, h * c_])
    else:
        X = np.column_stack([design(ad), tmpl])
    bb, C, chi, _ = wls(X, ad['w'], ad['e'])
    ll[str(fs)] = dict(phot_chi2=c, piE=float(np.hypot(p[3], p[4])), thetaE_lens_light=float(b2[5]), sig_ll=float(np.sqrt(C2[5, 5])), chi2_ll=chi2b,
                       thetaE_unrelated=float(bb[5]), sig_unrel=float(np.sqrt(C[5, 5])), chi2_unrel=chi)
out['fixed_fs'] = ll
# residual vs time near peak (transit level) for diagnosis
adt, _ = astro_data(sid, 'transit')
uE, uN = traj_from(P, adt['t'], RA, DEC, T0PAR); r = fit_thetaE(adt, uE, uN)
sE, sN = centroid_shift(uE, uN)
pred = r['thetaE'] * (sE * np.sin(adt['psi']) + sN * np.cos(adt['psi']))
pred76 = 0.765 * (sE * np.sin(adt['psi']) + sN * np.cos(adt['psi']))
near = np.argsort(np.abs(adt['t'] - P[0]))[:14]
out['near_peak_resid'] = [dict(dt=float(adt['t'][i] - P[0]), resid_plus_fitted_shift=float(r['resid'][i] * adt['e'][i] + pred[i]), shift_fit=float(pred[i]), shift_0p765=float(pred76[i]), err=float(adt['e'][i])) for i in sorted(near)]
# chi2 of forcing thetaE=0.765 vs best
for name, a_ in (('ccd', ad), ('transit', adt)):
    uE, uN = traj_from(P, a_['t'], RA, DEC, T0PAR); sE, sN = centroid_shift(uE, uN)
    tm = sE * np.sin(a_['psi']) + sN * np.cos(a_['psi'])
    b0, C0, chi_best, _ = wls(np.column_stack([design(a_), tm]), a_['w'], a_['e'])
    _, _, chi_f, _ = wls(design(a_), a_['w'] - 0.765 * tm, a_['e'])
    out[f'dchi2_force_0p765_{name}'] = float(chi_f - chi_best)
json.dump(out, open(os.path.join(OUT, 'control.json'), 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float)[:8000])

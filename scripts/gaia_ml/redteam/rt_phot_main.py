"""Photometric microlensing-parallax analysis (independent). Usage: python -I rt_phot_main.py [sid]"""
import sys, json, copy
sys.path.insert(0, '.')
from rt_phot import *

sid = int(sys.argv[1]) if len(sys.argv) > 1 else EVENT
cat = load_cat(sid); _, m = load_astrometry(sid)
RA, DEC = m['ra0'], m['dec0']
T0PAR = float(cat['paczynski0_tmax'])
out = dict(sid=sid, t0par=T0PAR)


def mk(data, **kw):
    fsb = kw.pop('fsbounds', None)
    M = PhotModel(data, RA, DEC, T0PAR, **kw)
    if fsb:
        M.fs = 'free'; M.fsbounds = fsb
    return M


def best_branches(M, cat):
    sols = multistart(M, cat)
    br = {}
    for c, p in sols:
        k = 'u0pos' if p[1] > 0 else 'u0neg'
        if k not in br and abs(p[1]) < 3 and 5 < p[2] < 2000:
            br[k] = (c, p)
    return br


def lin_info(M, p):
    r, l = M.resid(p, True)
    c = l[0]
    if M.fs == 'free':
        F0 = c[0] + c[1]; fs = c[0] / F0
    else:
        F0 = c[0]; fs = M.fs
    return dict(F0=float(F0), fs=float(fs), extra=[float(x) for x in c[2 if M.fs == 'free' else 1:]])


def polar_profile(M, branches, pimax=1.0, npi=101, nang=36):
    """Profile chi2 over pi_E vector (polar grid) for each u0 sign, re-fitting t0,u0,tE."""
    pis = np.linspace(0, pimax, npi); angs = np.deg2rad(np.arange(0, 360, 360 / nang))
    res = {}
    for k, (c0, p0) in branches.items():
        sgn = np.sign(p0[1])
        grid = np.full((npi, nang), np.nan); pars = np.full((npi, nang, 5), np.nan)
        for j, a in enumerate(angs):
            prev = p0.copy()
            for i, pm in enumerate(pis):
                pn, pe = pm * np.cos(a), pm * np.sin(a)
                best = None
                for st in (prev, p0, np.r_[p0[0], sgn * abs(p0[1]), p0[2], 0, 0]):
                    st = np.array(st, float).copy(); st[3], st[4] = pn, pe
                    if pm == 0: st[3], st[4] = 0.0, 0.0
                    try:
                        p, c = M.fit(st, fixed={3: pn, 4: pe})
                    except Exception:
                        continue
                    if np.sign(p[1]) != sgn and pm > 0:
                        continue
                    if best is None or c < best[0]:
                        best = (c, p)
                if best:
                    grid[i, j] = best[0]; pars[i, j] = best[1]; prev = best[1]
        res[k] = dict(pis=pis, angs=angs, chi2=grid, pars=pars)
    return res


def pi_interval(prof, dchi):
    """1-D interval on |pi_E| from the profile over direction & both branches."""
    allmin = min(np.nanmin(v['chi2']) for v in prof.values())
    pis = list(prof.values())[0]['pis']
    env = np.nanmin(np.stack([np.nanmin(v['chi2'], axis=1) for v in prof.values()]), axis=0) - allmin
    ok = pis[env <= dchi]
    return [float(ok.min()), float(ok.max())] if len(ok) else None, env


# ---------------- base fits ----------------
dG, ph = phot_data(sid, ('g',))
n = len(dG[0]['t'])
fits = {}
variants = {
    'fs1': dict(fs=1.0),
    'fs03_1': dict(fsbounds=(0.3, 1.0)),
    'fs1_linear': dict(fs=1.0, drift='linear'),
    'fs1_seasonal': dict(fs=1.0, drift='seasonal'),
    'fs1_linsea': dict(fs=1.0, drift='linsea'),
    'fs03_1_linear': dict(fsbounds=(0.3, 1.0), drift='linear'),
}
for vn, kw in variants.items():
    Mn = mk(dG, parallax=False, **kw)
    cn, pn = multistart(Mn, cat)[0]
    Mp = mk(dG, parallax=True, **kw)
    br = best_branches(Mp, cat)
    fits[vn] = dict(nopar=dict(chi2=cn, p=pn.tolist(), lin=lin_info(Mn, pn)),
                    par={k: dict(chi2=c, p=p.tolist(), piE=float(np.hypot(p[3], p[4])),
                                 phi_deg=float(np.rad2deg(np.arctan2(p[4], p[3])) % 360), lin=lin_info(Mp, p))
                         for k, (c, p) in br.items()})
    best = min(c for c, p in br.values())
    fits[vn]['dchi2_par_vs_nopar'] = cn - best
    npar_lin = 1 + (kw.get('fsbounds') is not None) + {'none': 0, 'linear': 1, 'seasonal': 2, 'linsea': 3}[kw.get('drift', 'none')]
    fits[vn]['dof_par'] = n - 5 - npar_lin
out['n_G'] = n
out['fits'] = fits

# error models: quoted, rescaled to chi2/dof=1 of best fs1 parallax model, x3
bestc = min(v['chi2'] for v in fits['fs1']['par'].values())
s_res = float(np.sqrt(bestc / fits['fs1']['dof_par']))
out['escale_rescaled'] = s_res
emods = {'quoted': 1.0, 'rescaled': s_res, 'x3': 3.0}
out['dchi2_par_vs_nopar_by_errmodel'] = {k: {vn: fits[vn]['dchi2_par_vs_nopar'] / s ** 2 for vn in fits} for k, s in emods.items()}
out['branch_dchi2_by_errmodel'] = {}
for k, s in emods.items():
    out['branch_dchi2_by_errmodel'][k] = {vn: ({b: (v['chi2'] - min(x['chi2'] for x in fits[vn]['par'].values())) / s ** 2
                                                for b, v in fits[vn]['par'].items()}) for vn in fits}

# baseline variability: points with |t - t0| > 3 tE (model A<1.003)
pbest = np.array(min(fits['fs1']['par'].values(), key=lambda v: v['chi2'])['p'])
b = dG[0]
base = np.abs(b['t'] - pbest[0]) > 3 * pbest[2]
fb = b['f'][base]; eb = b['e'][base]
wm = np.sum(fb / eb ** 2) / np.sum(1 / eb ** 2)
out['baseline'] = dict(n=int(base.sum()), chi2_const=float(np.sum(((fb - wm) / eb) ** 2)), mean=float(wm),
                       rms_frac=float(np.std(fb) / wm), median_err_frac=float(np.median(eb) / wm))
# Lomb-Scargle-ish: best sinusoid amplitude on baseline
from scipy.signal import lombscargle
fr = np.linspace(2 * np.pi / 2000, 2 * np.pi / 0.1, 20000)
pw = lombscargle(b['t'][base], fb - wm, fr, precenter=True)
out['baseline']['ls_best_period_d'] = float(2 * np.pi / fr[np.argmax(pw)])
# residual sinusoid fit amplitude at best period
P = 2 * np.pi / fr[np.argmax(pw)]
X = np.column_stack([np.ones(base.sum()), np.sin(2 * np.pi * b['t'][base] / P), np.cos(2 * np.pi * b['t'][base] / P)])
cc, *_ = np.linalg.lstsq(X / eb[:, None], fb / eb, rcond=None)
out['baseline']['ls_dchi2'] = float(out['baseline']['chi2_const'] - np.sum(((fb - X @ cc) / eb) ** 2))
out['baseline']['ls_amp_frac'] = float(np.hypot(cc[1], cc[2]) / wm)

# leave-one-visit-out (fs1)
loo = []
for v in np.unique(b['visit']):
    dd = [dict((k, (val[b['visit'] != v] if isinstance(val, np.ndarray) else val)) for k, val in b.items())]
    if len(dd[0]['t']) == len(b['t']):
        continue
    Mn = mk(dd, parallax=False, fs=1.0); cn, pn = multistart(Mn, cat)[0]
    Mp = mk(dd, parallax=True, fs=1.0); br = best_branches(Mp, cat)
    rec = dict(visit=int(v), n_drop=int(np.sum(b['visit'] == v)), t=float(np.mean(b['t'][b['visit'] == v])), chi2_nopar=cn)
    for k, (c, p) in br.items():
        rec[k] = dict(chi2=c, piE=float(np.hypot(p[3], p[4])), piN=float(p[3]), piEe=float(p[4]), u0=float(p[1]), tE=float(p[2]))
    rec['dchi2'] = cn - min(c for c, p in br.values())
    loo.append(rec)
out['loo_visit'] = loo

# G+BP+RP with 5-sigma iterative clipping of BP/RP vs best G model (variant)
d3, _ = phot_data(sid, ('g', 'bp', 'rp'))
Mg = mk(dG, parallax=True, fs=1.0)
for it in range(3):
    keep = []
    for bb in d3:
        uE, uN = traj(bb['t'], *pbest, RA, DEC, T0PAR)
        A = magnif(np.hypot(uE, uN)); w = 1 / bb['e']
        F0 = np.median(bb['f'] / A)
        z = (bb['f'] - F0 * A) / bb['e']
        mad = 1.4826 * np.median(np.abs(z - np.median(z)))
        ok = np.abs(z - np.median(z)) < 5 * max(mad, 1)
        keep.append(dict((k, (val[ok] if isinstance(val, np.ndarray) else val)) for k, val in bb.items()))
    d3c = keep
M3n = mk(d3c, parallax=False, fs=1.0); c3n, p3n = multistart(M3n, cat)[0]
M3 = mk(d3c, parallax=True, fs=1.0); br3 = best_branches(M3, cat)
out['gbprp_clipped'] = dict(n=[len(x['t']) for x in d3c], chi2_nopar=c3n,
                            par={k: dict(chi2=c, p=p.tolist(), piE=float(np.hypot(p[3], p[4]))) for k, (c, p) in br3.items()},
                            chi2_per_band=[float(np.sum(r ** 2)) for r in np.split(M3.resid(min(br3.values(), key=lambda x: x[0])[1]), np.cumsum([len(x['t']) for x in d3c])[:-1])])

# polar profiles for fs1 and fs03_1 and fs1_linsea
profs = {}
for vn in (['fs1', 'fs03_1', 'fs1_linsea'] if 'noprofile' not in sys.argv else ['fs1']):
    M = mk(dG, parallax=True, **variants[vn])
    br = {k: (v['chi2'], np.array(v['p'])) for k, v in fits[vn]['par'].items()}
    pr = polar_profile(M, br, **({} if 'noprofile' not in sys.argv else dict(pimax=0.3, npi=31, nang=24)))
    profs[vn] = pr
    out.setdefault('piE_intervals', {})[vn] = {}
    for ek, s in emods.items():
        prs = {k: dict(v, chi2=v['chi2'] / s ** 2) for k, v in pr.items()}
        i1, env = pi_interval(prs, 1.0); i4, _ = pi_interval(prs, 4.0)
        out['piE_intervals'][vn][ek] = dict(d1=i1, d4=i4, env=env.tolist())
    np.savez(os.path.join(OUT, f'phot_profile_{sid}_{vn}.npz'), **{f'{k}_{f}': v[f] for k, v in pr.items() for f in ('pis', 'angs', 'chi2', 'pars')})

json.dump(out, open(os.path.join(OUT, f'phot_{sid}.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
print(json.dumps({k: out[k] for k in ['n_G', 'escale_rescaled', 'dchi2_par_vs_nopar_by_errmodel', 'baseline']}, indent=1, default=float))
for vn in fits:
    print(vn, 'nopar %.2f' % fits[vn]['nopar']['chi2'], {k: (round(v['chi2'], 2), round(v['piE'], 4), round(v['phi_deg'], 1), round(v['p'][1], 3), round(v['p'][2], 1), round(v['lin']['fs'], 3)) for k, v in fits[vn]['par'].items()})
for r in loo:
    print('LOO', r['visit'], r['n_drop'], round(r['t']), 'dchi2 %.1f' % r['dchi2'], {k: (round(r[k]['chi2'], 1), round(r[k]['piE'], 3)) for k in ('u0pos', 'u0neg') if k in r})
print('gbprp', out['gbprp_clipped']['n'], out['gbprp_clipped']['chi2_nopar'], {k: (round(v['chi2'], 1), round(v['piE'], 3)) for k, v in out['gbprp_clipped']['par'].items()}, out['gbprp_clipped']['chi2_per_band'])
for vn in out['piE_intervals']:
    print('piE interval', vn, {k: (v['d1'], v['d4']) for k, v in out['piE_intervals'][vn].items()})

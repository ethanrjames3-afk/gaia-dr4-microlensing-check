"""Joint photometry+astrometry profile likelihood for the lens mass.
chi2_tot(M) = min_p [ chi2_phot(p)/sp^2 + chi2_ast(p, thetaE = M*kappa*|piE(p)|)/1 ]  (astro errors per model)
Usage: python -I rt_joint.py [sid]"""
import sys, json
sys.path.insert(0, '.')
from rt_phot import *
from rt_astro import *
from scipy.optimize import least_squares, lsq_linear
DMAX = None

sid = int(sys.argv[1]) if len(sys.argv) > 1 else EVENT
cat = load_cat(sid); _, m = load_astrometry(sid)
RA, DEC = m['ra0'], m['dec0']
PH = json.load(open(os.path.join(OUT, f'phot_{sid}.json')))
AS = json.load(open(os.path.join(OUT, f'astro_{sid}.json')))
T0PAR = PH['t0par']
dG, _ = phot_data(sid, ('g',))
Mgrid = np.exp(np.linspace(np.log(0.2), np.log(40), 70))


def make_resid(M, ad, phot_model, sp, variant):
    s_, c_ = np.sin(ad['psi']), np.cos(ad['psi'])
    X0 = design(ad)
    w = 1 / ad['e']

    def f(q, sgn):
        p = q
        if p[2] <= 1 or (np.sign(p[1]) != sgn):
            return np.full(len(dG[0]['t']) + len(ad['t']), 1e3)
        rp = phot_model.resid(p) / sp
        uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR)
        sE, sN = centroid_shift(uE, uN)
        th = M * KAPPA * np.hypot(p[3], p[4])
        tmpl = sE * s_ + sN * c_
        X = X0
        if variant == 'fs03_1':
            r_, lins = phot_model.resid(p, True); cc = lins[0]; F0 = cc[0] + cc[1]; fs = cc[0] / F0
            A = magnif(np.hypot(uE, uN)); den = fs * A + 1 - fs
            tmpl = tmpl * fs * A / den
            h = fs * A / den
            if fs < 0.999:
                X = np.column_stack([X0, h * s_, h * c_])
        y = ad['w'] - th * tmpl
        if variant == 'fs03_1' and DMAX is not None and X.shape[1] == 7:
            lo = np.r_[np.full(5, -np.inf), -DMAX, -DMAX]; hi = -lo
            b = lsq_linear(X * w[:, None], y * w, bounds=(lo, hi)).x
        else:
            b, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
        ra_ = (y - X @ b) * w
        return np.concatenate([rp, ra_])
    return f


def profile(ad, sp, variant, branches):
    kw = dict(fs=1.0)
    if variant == 'fs1_linsea':
        kw['drift'] = 'linsea'
    pm = PhotModel(dG, RA, DEC, T0PAR, parallax=True, **kw)
    if variant == 'fs03_1':
        pm.fs = 'free'; pm.fsbounds = (0.3, 1.0)
    res = {}
    for k, p0 in branches.items():
        sgn = np.sign(p0[1]); prev = np.array(p0, float)
        curve = []
        for M in Mgrid:
            f = make_resid(M, ad, pm, sp, variant)
            best = None
            starts = [prev, np.array(p0, float)]
            # also a start with piE scaled to match the astrometric thetaE
            for st in starts:
                try:
                    r = least_squares(lambda q: f(q, sgn), st, method='lm', x_scale='jac', max_nfev=3000)
                except Exception:
                    continue
                c = float(r.fun @ r.fun)
                if best is None or c < best[0]:
                    best = (c, r.x)
            prev = best[1]
            pp = best[1]; rp = pm.resid(pp) / sp
            curve.append(dict(M=float(M), chi2=best[0], chi2_phot=float(rp @ rp), piE=float(np.hypot(pp[3], pp[4])),
                              thetaE=float(M * KAPPA * np.hypot(pp[3], pp[4])), p=pp.tolist()))
        # second pass downward to fix warm-start path dependence
        prev = np.array(curve[-1]['p'])
        for i in range(len(Mgrid) - 1, -1, -1):
            f = make_resid(Mgrid[i], ad, pm, sp, variant)
            try:
                r = least_squares(lambda q: f(q, sgn), prev, method='lm', x_scale='jac', max_nfev=3000)
                c = float(r.fun @ r.fun)
                if c < curve[i]['chi2'] - 1e-6:
                    pp = r.x; rp = pm.resid(pp) / sp
                    curve[i] = dict(M=float(Mgrid[i]), chi2=c, chi2_phot=float(rp @ rp), piE=float(np.hypot(pp[3], pp[4])),
                                    thetaE=float(Mgrid[i] * KAPPA * np.hypot(pp[3], pp[4])), p=pp.tolist())
                prev = np.array(curve[i]['p'])
            except Exception:
                pass
        res[k] = curve
    return res


def summarize(res):
    gmin = min(min(c['chi2'] for c in cv) for cv in res.values())
    s = {}
    for k, cv in res.items():
        ch = np.array([c['chi2'] for c in cv]) - gmin
        bmin = ch.min()
        Ms = Mgrid
        def interval(level, ref):
            ok = Ms[ch - ref <= level]
            return [float(ok.min()), float(ok.max())] if len(ok) else None
        lM = np.log(Ms)
        s[k] = dict(branch_dchi2_vs_global=float(bmin), M_best=float(Ms[np.argmin(ch)]),
                    M68_branch=interval(1.0, bmin), M95_branch=interval(3.84, bmin), M95_global=interval(3.84, 0.0),
                    dchi2_at_1p4_vs_global=float(np.interp(np.log(1.4), lM, ch)), dchi2_at_3_vs_global=float(np.interp(np.log(3.0), lM, ch)),
                    dchi2_at_1p4_vs_branch=float(np.interp(np.log(1.4), lM, ch) - bmin), dchi2_at_3_vs_branch=float(np.interp(np.log(3.0), lM, ch) - bmin),
                    dchi2_at_5_vs_global=float(np.interp(np.log(5.0), lM, ch)))
    allch = np.min(np.stack([np.array([c['chi2'] for c in cv]) - gmin for cv in res.values()]), axis=0)
    ok = Mgrid[allch <= 3.84]
    s['envelope'] = dict(M95=[float(ok.min()), float(ok.max())] if len(ok) else None,
                         smallest_M_not_excluded_95=float(ok.min()) if len(ok) else None,
                         dchi2_at_1p4=float(np.interp(np.log(1.4), np.log(Mgrid), allch)),
                         dchi2_at_3=float(np.interp(np.log(3.0), np.log(Mgrid), allch)))
    # finer estimate of smallest M via interpolation in logM
    lm = np.log(Mgrid); j = np.where(allch <= 3.84)[0]
    if len(j) and j[0] > 0:
        i = j[0]
        x = np.interp(3.84, [allch[i], allch[i - 1]], [lm[i], lm[i - 1]])
        s['envelope']['smallest_M_not_excluded_95_interp'] = float(np.exp(x))
    return s


branches = {k: np.array(v['p']) for k, v in PH['fits']['fs1']['par'].items()}
bestk = AS['best_branch']
astro_models = {
    'transit_quoted': (0.0, 1.0),
    'transit_jitter_lensmodel': (AS['error_models'][bestk]['transit_jitter_lensmodel']['jitter'], 1.0),
    'transit_jitter_nullmodel': (AS['error_models'][bestk]['transit_jitter_nullmodel']['jitter'], 1.0),
    'transit_x2': (0.0, 2.0),
}
phot_models = {'quoted': 1.0, 'rescaled': PH['escale_rescaled'], 'x3': 3.0}
only = sys.argv[2] if len(sys.argv) > 2 else None
if only in ('blend200', 'blend50'):
    DMAX = 200.0 if only == 'blend200' else 50.0
    astro_models = {k: astro_models[k] for k in ('transit_quoted', 'transit_jitter_nullmodel')}
out = dict(sid=sid, Mgrid=Mgrid.tolist(), astro_jitters={k: v[0] for k, v in astro_models.items()}, runs={})
for an, (jit, mult) in astro_models.items():
    ad, _ = astro_data(sid, 'transit', jitter=jit); ad['e'] = ad['e'] * mult
    for pn_, sp in phot_models.items():
        variants = ['fs1']
        if only in ('blend200', 'blend50'):
            variants = ['fs03_1']
        elif an in ('transit_quoted', 'transit_jitter_nullmodel'):
            variants += ['fs03_1', 'fs1_linsea']
        for v in variants:
            res = profile(ad, sp, v, branches)
            key = f'astro={an}|phot={pn_}|{v}' + (('_d%dmas' % DMAX) if only in ('blend200', 'blend50') else '')
            out['runs'][key] = dict(summary=summarize(res), curves={k: [dict(M=c['M'], chi2=c['chi2'], chi2_phot=c['chi2_phot'], piE=c['piE'], thetaE=c['thetaE']) for c in cv] for k, cv in res.items()})
            sm = out['runs'][key]['summary']
            print(key, json.dumps(sm['envelope']), {k: (round(x['branch_dchi2_vs_global'], 1), round(x['M_best'], 2), x['M95_branch']) for k, x in sm.items() if k != 'envelope'}, flush=True)
json.dump(out, open(os.path.join(OUT, f'joint_{sid}' + (('_' + only) if only in ('blend200', 'blend50') else '') + '.json'), 'w'), indent=1)

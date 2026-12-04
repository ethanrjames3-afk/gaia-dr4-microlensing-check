"""Astrometric theta_E analysis with null tests. Usage: python -I rt_astro_main.py [sid]
Requires phot_<sid>.json from rt_phot_main.py."""
import sys, json
sys.path.insert(0, '.')
from rt_phot import *
from rt_astro import *
from scipy.optimize import brentq, least_squares

sid = int(sys.argv[1]) if len(sys.argv) > 1 else EVENT
rng = np.random.default_rng(12345)
cat = load_cat(sid); _, m = load_astrometry(sid)
RA, DEC = m['ra0'], m['dec0']
PH = json.load(open(os.path.join(OUT, f'phot_{sid}.json')))
T0PAR = PH['t0par']
br = {k: np.array(v['p']) for k, v in PH['fits']['fs1']['par'].items()}
bestk = min(PH['fits']['fs1']['par'], key=lambda k: PH['fits']['fs1']['par'][k]['chi2'])
P = br[bestk]
pn = np.array(PH['fits']['fs1']['nopar']['p'])
out = dict(sid=sid, best_branch=bestk, phot_best=P.tolist())


def fitp(ad, p):
    uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR)
    return fit_thetaE(ad, uE, uN)


def summ(r):
    return dict(thetaE=float(r['thetaE']), sig=float(r['sig']), dchi2=float(r['dchi2']), chi2=float(r['chi2']), dof=int(r['dof']))


def jitter_for(ad0_kw, p, null=False):
    """Per-transit jitter s such that chi2/dof = 1 (transit-mean data)."""
    def g(s):
        ad, _ = astro_data(sid, mode='transit', jitter=s, **ad0_kw)
        r = fitp(ad, p)
        c = r['chi2_null'] if null else r['chi2']
        dof = r['dof'] + (1 if null else 0)
        return c / dof - 1
    if g(0) <= 0:
        return 0.0
    return brentq(g, 0, 5)


# ---------- 1. error models, both branches ----------
em = {}
for k, p in br.items():
    rec = {}
    ad, _ = astro_data(sid, 'ccd'); rec['ccd_quoted'] = summ(fitp(ad, p))
    ad, _ = astro_data(sid, 'ccd', add_excess=True); rec['ccd_plus_excess'] = summ(fitp(ad, p))
    ad, _ = astro_data(sid, 'transit'); rec['transit_quoted'] = summ(fitp(ad, p))
    s1 = jitter_for({}, p, null=False); ad, _ = astro_data(sid, 'transit', jitter=s1)
    rec['transit_jitter_lensmodel'] = dict(summ(fitp(ad, p)), jitter=s1)
    s2 = jitter_for({}, p, null=True); ad, _ = astro_data(sid, 'transit', jitter=s2)
    rec['transit_jitter_nullmodel'] = dict(summ(fitp(ad, p)), jitter=s2)
    ad, _ = astro_data(sid, 'ccd', use='allaf'); rec['ccd_allAF_noclip'] = summ(fitp(ad, p))
    ad, _ = astro_data(sid, 'ccd', use='allaf', clip_ccd=5); rec['ccd_allAF_clip5sig'] = dict(summ(fitp(ad, p)), n=len(ad['t']))
    ad, _ = astro_data(sid, 'ccd', use='agis', clip_ccd=5); rec['ccd_agis_clip5sig'] = dict(summ(fitp(ad, p)), n=len(ad['t']))
    # transit-level errors x2 (harsh)
    ad, _ = astro_data(sid, 'transit'); ad['e'] = ad['e'] * 2; rec['transit_x2'] = summ(fitp(ad, p))
    em[k] = rec
out['error_models'] = em
print('error models', json.dumps(em, indent=0)[:3000])

ad_t, _ = astro_data(sid, 'transit')
ad_c, _ = astro_data(sid, 'ccd')
out['within_transit_rchi2_median'] = float(np.median(ad_t['rchi_in'] ** 2))
out['n_transits'] = int(len(ad_t['t'])); out['n_ccd'] = int(len(ad_c['t']))

# ---------- 2. bootstrap over transits (ccd data) & wild bootstrap null ----------
base = fitp(ad_c, P)
tr = np.unique(ad_c['transit'])
bs = []
for i in range(1000):
    pick = rng.choice(tr, len(tr))
    idx = np.concatenate([np.where(ad_c['transit'] == q)[0] for q in pick])
    ad = {k: v[idx] for k, v in ad_c.items()}
    bs.append(fitp(ad, P)['thetaE'])
out['bootstrap_transits'] = dict(mean=float(np.mean(bs)), std=float(np.std(bs)), p2p5=float(np.percentile(bs, 2.5)), p97p5=float(np.percentile(bs, 97.5)))
# wild bootstrap null (transit level): residuals of lens model, random sign per transit, added to null model
uE, uN = traj_from(P, ad_t['t'], RA, DEC, T0PAR)
r_t = fit_thetaE(ad_t, uE, uN)
sE, sN = centroid_shift(uE, uN)
X = design(ad_t, sE, sN); b = r_t['par']
model_null = design(ad_t) @ b
resid = ad_t['w'] - X @ np.r_[b, r_t['thetaE']]
nullth = []
for i in range(2000):
    adw = dict(ad_t); adw['w'] = model_null + resid * rng.choice([-1, 1], len(resid))
    nullth.append(fit_thetaE(adw, uE, uN)['thetaE'])
out['wild_bootstrap_null'] = dict(std=float(np.std(nullth)), max_abs=float(np.max(np.abs(nullth))), frac_ge_obs=float(np.mean(np.abs(nullth) >= abs(r_t['thetaE']))))

# ---------- 3. leave-one-visit-out, influence ----------
vis = np.r_[0, np.cumsum(np.diff(ad_t['t']) > 5)]
loo = []
for v in np.unique(vis):
    keep = ad_t['transit'][vis != v]
    ad, _ = astro_data(sid, 'ccd', keep_transits=keep)
    r = fitp(ad, P)
    loo.append(dict(visit=int(v), t=float(ad_t['t'][vis == v].mean()), ndrop=int(np.sum(vis == v)), thetaE=float(r['thetaE']), sig=float(r['sig']), dchi2=float(r['dchi2'])))
out['loo_visit'] = loo
th = np.array([l['thetaE'] for l in loo])
out['loo_visit_range'] = [float(th.min()), float(th.max())]

# ---------- 4. scan-direction splits ----------
splits = {}
psi = np.mod(ad_t['psi'], 2 * np.pi)
for name, sel in {'psi_0_180': psi < np.pi, 'psi_180_360': psi >= np.pi,
                  'mostly_RA_scan(|sin|>0.707)': np.abs(np.sin(psi)) > 0.7071, 'mostly_Dec_scan': np.abs(np.sin(psi)) <= 0.7071,
                  'first_half_time': ad_t['t'] < np.median(ad_t['t']), 'second_half_time': ad_t['t'] >= np.median(ad_t['t'])}.items():
    ad, _ = astro_data(sid, 'ccd', keep_transits=ad_t['transit'][sel])
    try:
        splits[name] = dict(summ(fitp(ad, P)), n_transits=int(sel.sum()))
    except np.linalg.LinAlgError:
        splits[name] = 'singular'
out['splits'] = splits

# ---------- 5. along/cross-track template split ----------
def comps(ad, p):
    uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR)
    pm = np.hypot(p[3], p[4]); eE, eN = p[4] / pm, p[3] / pm
    u2 = uE ** 2 + uN ** 2
    along = (uE * eE + uN * eN) / (u2 + 2)
    perp = (uE * (-eN) + uN * eE) / (u2 + 2)
    s, c = np.sin(ad['psi']), np.cos(ad['psi'])
    return along * (eE * s + eN * c), perp * (-eN * s + eE * c)
a1, a2 = comps(ad_c, P)
X = np.column_stack([design(ad_c), a1, a2])
bb, C, chi, _ = wls(X, ad_c['w'], ad_c['e'])
diag = {}
for k, p in br.items():
    q = p.copy(); phi_ = np.arctan2(p[4], p[3])
    uE, uN = traj_phi(ad_c['t'], p[0], p[1], p[2], phi_)
    r0 = fit_thetaE(ad_c, uE, uN); r1 = fitp(ad_c, p)
    diag[k] = dict(with_parallax=summ(r1), same_params_parallax_off=summ(r0))
out['branch_parallax_diag'] = diag
out['along_cross_split'] = dict(theta_along=float(bb[5]), sig_along=float(np.sqrt(C[5, 5])), theta_cross=float(bb[6]), sig_cross=float(np.sqrt(C[6, 6])),
                                corr=float(C[5, 6] / np.sqrt(C[5, 5] * C[6, 6])))

# ---------- 6. photocentre (variable blend) alternative ----------
def photocentre_cols(ad, p):
    uE, uN = traj_from(p, ad['t'], RA, DEC, T0PAR)
    A = magnif(np.hypot(uE, uN)); h = 1 - 1 / A
    s, c = np.sin(ad['psi']), np.cos(ad['psi'])
    return np.column_stack([h * s, h * c])
alt = {}
X0 = design(ad_c); _, _, chi0, _ = wls(X0, ad_c['w'], ad_c['e'])
Xp = np.column_stack([X0, photocentre_cols(ad_c, P)]); bp_, Cp, chip, _ = wls(Xp, ad_c['w'], ad_c['e'])
uE, uN = traj_from(P, ad_c['t'], RA, DEC, T0PAR); sE, sN = centroid_shift(uE, uN)
s_, c_ = np.sin(ad_c['psi']), np.cos(ad_c['psi'])
Xl = np.column_stack([X0, sE * s_ + sN * c_]); _, _, chil, _ = wls(Xl, ad_c['w'], ad_c['e'])
Xb = np.column_stack([Xl, photocentre_cols(ad_c, P)]); bb_, Cb, chib, _ = wls(Xb, ad_c['w'], ad_c['e'])
alt['chi2_null'] = chi0; alt['chi2_photocentre(2par)'] = chip; alt['chi2_lens(1par)'] = chil; alt['chi2_lens+photocentre(3par)'] = chib
alt['photocentre_vec_mas'] = bp_[5:7].tolist(); alt['photocentre_amp_mas'] = float(np.hypot(*bp_[5:7]))
alt['thetaE_with_photocentre'] = float(bb_[5]); alt['thetaE_with_photocentre_sig'] = float(np.sqrt(Cb[5, 5]))
# same with no-parallax photometric model for h
Xp2 = np.column_stack([X0, photocentre_cols(ad_c, np.r_[pn[:3], 1e-9, 0])]); _, _, chip2, _ = wls(Xp2, ad_c['w'], ad_c['e'])
alt['chi2_photocentre_noparLC'] = chip2
out['photocentre_alternative'] = alt

# ---------- 7. acceleration terms ----------
acc = {}
for name, powers in {'7par': [2], '9par': [2, 3]}.items():
    dt = (ad_c['t'] - TREF) / 365.25
    extra = []
    for pw in powers:
        extra += [s_ * dt ** pw, c_ * dt ** pw]
    X0a = np.column_stack([X0] + extra); _, _, c0a, _ = wls(X0a, ad_c['w'], ad_c['e'])
    Xla = np.column_stack([X0a, sE * s_ + sN * c_]); ba, Ca, cla, _ = wls(Xla, ad_c['w'], ad_c['e'])
    acc[name] = dict(thetaE=float(ba[-1]), sig=float(np.sqrt(Ca[-1, -1])), dchi2=float(c0a - cla), chi2_null=float(c0a))
out['acceleration'] = acc

# ---------- 8. phi curve (no-parallax photometry, fine grid) & astrometry-only fit ----------
phis = np.deg2rad(np.arange(0, 360, 2))
curve = {}
for su in (1, -1):
    cc = []
    for ph_ in phis:
        uE, uN = traj_phi(ad_c['t'], pn[0], su * abs(pn[1]), pn[2], ph_)
        r = fit_thetaE(ad_c, uE, uN); cc.append((r['chi2'], r['thetaE'], r['sig']))
    curve['u0pos' if su > 0 else 'u0neg'] = np.array(cc)
allc = np.concatenate([curve[k][:, 0] for k in curve])
phi_phot = np.arctan2(P[4], P[3]) % (2 * np.pi)
out['phi_curve'] = dict(phi_deg=np.rad2deg(phis).tolist(), **{k: v.tolist() for k, v in curve.items()},
                        phi_phot_deg=float(np.rad2deg(phi_phot)))
# best phi: positive theta convention
bestrows = []
for k, v in curve.items():
    j = np.argmin(v[:, 0]); bestrows.append((v[j, 0], k, float(np.rad2deg(phis[j])), v[j, 1], v[j, 2]))
bestrows.sort()
c_, k_, phideg, thv, ths = bestrows[0]
# NOTE: traj_phi(u0, phi+180) = -traj_phi(u0, phi): (phi+180, -theta) is the SAME solution at the SAME u0.
raw_theta_sign = float(np.sign(thv))
if thv < 0:
    phideg = (phideg + 180) % 360; thv = -thv
out['phi_best_astrometric'] = dict(chi2=float(c_), u0sign=k_, phi_deg=phideg, thetaE=float(thv), sig=float(ths), raw_theta_sign=raw_theta_sign)
out['phi_curve_best_per_u0sign'] = {k: dict(chi2=float(v[:, 0].min()), dchi2_vs_best=float(v[:, 0].min() - c_)) for k, v in curve.items()}
# chi2 at the photometric phi (nearest grid) for the same u0 sign as phot branch
kk = 'u0pos' if P[1] > 0 else 'u0neg'
j = int(np.round(np.rad2deg(phi_phot) / 2)) % len(phis)
out['phi_curve_at_phot_phi'] = dict(chi2=float(curve[kk][j, 0]), dchi2_vs_best=float(curve[kk][j, 0] - c_), thetaE=float(curve[kk][j, 1]))
# delta-chi2 interval on phi (Delta chi2 < 4)
ok = []
for k, v in curve.items():
    for jj in range(len(phis)):
        if v[jj, 0] - c_ < 4:
            pdg = np.rad2deg(phis[jj]) if np.sign(v[jj, 1]) > 0 else (np.rad2deg(phis[jj]) + 180) % 360
            ok.append((k, pdg))
out['phi_allowed_dchi2_lt4'] = ok

# astrometry-only: free t0, tE, u0, phi (no parallax)
def ares(q):
    t0, u0, tE, ph_ = q
    if tE <= 1:
        return np.full(len(ad_c['t']), 1e3)
    uE, uN = traj_phi(ad_c['t'], t0, u0, tE, ph_)
    sE_, sN_ = centroid_shift(uE, uN)
    X = design(ad_c, sE_, sN_); b, C, chi, r = wls(X, ad_c['w'], ad_c['e'])
    return r
best = None
for t0s in np.arange(2200, 2700, 50):
    for tEs in (40, 90, 200):
        for u0s in (0.3, 0.7, 1.5, -0.3, -0.7, -1.5):
            for phs in np.deg2rad(np.arange(0, 360, 60)):
                try:
                    r = least_squares(ares, [t0s, u0s, tEs, phs], method='lm', max_nfev=400)
                except Exception:
                    continue
                c = float(r.fun @ r.fun)
                if best is None or c < best[0]:
                    best = (c, r.x)
q = best[1]
uE, uN = traj_phi(ad_c['t'], *q); rr = fit_thetaE(ad_c, uE, uN)
th_ = rr['thetaE']; phd = np.rad2deg(q[3]) % 360; u0q = q[1]; raw_sign_ao = float(np.sign(th_))
if th_ < 0:
    th_ = -th_; phd = (phd + 180) % 360
out['astrometry_only'] = dict(raw_theta_sign=raw_sign_ao, chi2=best[0], t0=float(q[0]), u0=float(u0q), tE=float(abs(q[2])), phi_deg=float(phd), thetaE=float(th_), dchi2_vs_null=float(rr['dchi2']),
                              chi2_with_phot_traj=float(base['chi2']))

best_opp = None
for t0s in np.arange(2200, 2700, 50):
    for tEs in (40, 90, 200):
        for u0s in ((0.3, 0.7, 1.5) if u0q < 0 else (-0.3, -0.7, -1.5)):
            for phs in np.deg2rad(np.arange(0, 360, 60)):
                try:
                    r = least_squares(lambda qq: ares(qq) if np.sign(qq[1]) == np.sign(u0s) else np.full(len(ad_c['t']), 1e3), [t0s, u0s, tEs, phs], method='lm', max_nfev=400)
                except Exception:
                    continue
                c = float(r.fun @ r.fun)
                if best_opp is None or c < best_opp[0]:
                    best_opp = (c, r.x)
out['astrometry_only_opposite_u0'] = dict(chi2=best_opp[0], dchi2_vs_best=best_opp[0] - best[0], t0=float(best_opp[1][0]), u0=float(best_opp[1][1]), tE=float(abs(best_opp[1][2])))

# ---------- 9. placebo t0 scans ----------
def scan_t0(ad, t0s, u0abs, tE):
    res = []
    for t0 in t0s:
        bestd = -1
        for su in (1, -1):
            for ph_ in np.deg2rad(np.arange(0, 180, 10)):
                uE, uN = traj_phi(ad['t'], t0, su * u0abs, tE, ph_)
                r = fit_thetaE(ad, uE, uN)
                bestd = max(bestd, r['dchi2'])
        res.append(bestd)
    return np.array(res)
t0s = np.arange(1500, 3900, 20.0)
raw = scan_t0(ad_t, t0s, abs(pn[1]), pn[2])
# residual data: remove best lens signal from transit data
uE, uN = traj_from(P, ad_t['t'], RA, DEC, T0PAR); sE, sN = centroid_shift(uE, uN)
adr = dict(ad_t); adr['w'] = ad_t['w'] - r_t['thetaE'] * (sE * np.sin(ad_t['psi']) + sN * np.cos(ad_t['psi']))
resd = scan_t0(adr, t0s, abs(pn[1]), pn[2])
far = np.abs(t0s - P[0]) > 3 * P[2]
out['placebo_t0'] = dict(t0=t0s.tolist(), dchi2_raw=raw.tolist(), dchi2_after_removing_signal=resd.tolist(),
                         raw_max_far=float(raw[far].max()), resid_max_all=float(resd.max()), resid_p95=float(np.percentile(resd, 95)),
                         raw_at_true=float(raw[np.argmin(np.abs(t0s - P[0]))]))
# placebo with jittered (transit_jitter_nullmodel) errors too
s2 = em[bestk]['transit_jitter_nullmodel']['jitter']
adj, _ = astro_data(sid, 'transit', jitter=s2); adjr = dict(adj); adjr['w'] = adr['w']
out['placebo_t0']['resid_max_jitter_null'] = float(scan_t0(adjr, t0s, abs(pn[1]), pn[2]).max())

# ---------- 10. propagate photometric uncertainty (Metropolis on G photometry) ----------
dG, _ = phot_data(sid, ('g',))
def mcmc(p0, escale, nstep=30000, sgn=None):
    M = PhotModel(dG, RA, DEC, T0PAR, parallax=True, fs=1.0, escale=escale)
    cur = np.array(p0, float); cc = M.chi2(cur)
    step = np.array([1.5, 0.01, 2.0, 0.01, 0.01]) * escale
    chain = []; acc_ = 0
    for i in range(nstep):
        prop = cur + step * rng.standard_normal(5)
        if sgn is not None and np.sign(prop[1]) != sgn:
            chain.append(cur.copy()); continue
        cp = M.chi2(prop)
        if np.log(rng.random()) < -(cp - cc) / 2:
            cur, cc = prop, cp; acc_ += 1
        chain.append(cur.copy())
    return np.array(chain[nstep // 5::50]), acc_ / nstep
prop = {}
for ek, es in {'quoted': 1.0, 'x3': 3.0}.items():
    for k, p in br.items():
        ch, ar = mcmc(p, es, sgn=np.sign(p[1]))
        ths = []
        for q in ch:
            ths.append(fitp(ad_c, q)['thetaE'])
        ths = np.array(ths); pis = np.hypot(ch[:, 3], ch[:, 4])
        prop[f'{ek}_{k}'] = dict(acc=ar, n=len(ch), thetaE_mean=float(ths.mean()), thetaE_std_phot=float(ths.std()),
                                 thetaE_p2p5=float(np.percentile(ths, 2.5)), thetaE_p97p5=float(np.percentile(ths, 97.5)),
                                 piE_med=float(np.median(pis)), piE_p2p5=float(np.percentile(pis, 2.5)), piE_p97p5=float(np.percentile(pis, 97.5)),
                                 mass_med=float(np.median(ths / (KAPPA * pis))), mass_p2p5=float(np.percentile(ths / (KAPPA * pis), 2.5)),
                                 mass_p97p5=float(np.percentile(ths / (KAPPA * pis), 97.5)))
out['phot_propagation'] = prop

# ---------- 11. blending made consistent ----------
blend = []
for fs in (0.3, 0.5, 0.7, 0.85, 1.0):
    M = PhotModel(dG, RA, DEC, T0PAR, parallax=True, fs=fs)
    sols = multistart(M, cat)
    for c, p in sols:
        if abs(p[1]) > 3 or p[2] > 2000:
            continue
        uE, uN = traj_from(p, ad_c['t'], RA, DEC, T0PAR)
        u2 = uE ** 2 + uN ** 2; A = magnif(np.sqrt(u2)); den = fs * A + 1 - fs
        s_, c_ = np.sin(ad_c['psi']), np.cos(ad_c['psi'])
        # unrelated blend: diluted shift + photocentre term (2 free)
        tE_ = fs * A / den * uE / (u2 + 2); tN_ = fs * A / den * uN / (u2 + 2)
        h = fs * A / den
        X = np.column_stack([design(ad_c), tE_ * s_ + tN_ * c_] + ([h * s_, h * c_] if fs < 1 else []))
        b1, C1, chi1, _ = wls(X, ad_c['w'], ad_c['e'])
        # blend = lens light: centroid rel. source = thetaE*[fsA u/(u^2+2) - (1-fs) u]/den
        lE = (fs * A * uE / (u2 + 2) - (1 - fs) * uE) / den; lN = (fs * A * uN / (u2 + 2) - (1 - fs) * uN) / den
        X2 = np.column_stack([design(ad_c), lE * s_ + lN * c_]); b2, C2, chi2b, _ = wls(X2, ad_c['w'], ad_c['e'])
        blend.append(dict(fs=fs, phot_chi2=c, u0=float(p[1]), tE=float(p[2]), piE=float(np.hypot(p[3], p[4])),
                          unrelated=dict(thetaE=float(b1[5]), sig=float(np.sqrt(C1[5, 5])), chi2=chi1),
                          lens_light=dict(thetaE=float(b2[5]), sig=float(np.sqrt(C2[5, 5])), chi2=chi2b)))
        if len([x for x in blend if x['fs'] == fs]) >= 2:
            break
out['blend_consistent'] = blend

json.dump(out, open(os.path.join(OUT, f'astro_{sid}.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
for k in ['within_transit_rchi2_median', 'bootstrap_transits', 'wild_bootstrap_null', 'loo_visit_range', 'splits', 'along_cross_split',
          'photocentre_alternative', 'acceleration', 'phi_best_astrometric', 'phi_curve_at_phot_phi', 'astrometry_only', 'phot_propagation']:
    print(k, json.dumps(out[k], default=float))
print('placebo', {k: v for k, v in out['placebo_t0'].items() if not isinstance(v, list)})
for x in blend:
    print('blend', x)
print('phi allowed', out['phi_allowed_dchi2_lt4'][:40])

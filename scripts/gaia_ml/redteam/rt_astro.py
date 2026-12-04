"""Independent astrometric fit: 5 linear source parameters + signed theta_E, trajectory fixed."""
import numpy as np
from rt_core import *

TREF = 2739.375  # J2017.5 in days since J2010.0 (any value works; only defines pos zero point)


def astro_data(sid, mode='ccd', use='agis', jitter=0.0, add_excess=False, drop_transits=None,
               keep_transits=None, clip_ccd=None):
    """mode 'ccd': per-CCD AF data.  mode 'transit': weighted mean per transit (AF CCDs).
    use 'agis': used_by_agis_al only; 'allaf': all AF CCDs (exclude sky mapper).
    jitter: per-transit extra noise (mas) added in quadrature to the transit-mean error
    (mode transit) or per-CCD (mode ccd: added per CCD).  add_excess: add catalogue
    agis_source_excess_noise per CCD in quadrature."""
    a, m = load_astrometry(sid)
    a = a[a.ccd > 0]
    if use == 'agis':
        a = a[a.used]
    if drop_transits is not None:
        a = a[~a.transit.isin(drop_transits)]
    if keep_transits is not None:
        a = a[a.transit.isin(keep_transits)]
    if clip_ccd is not None:
        # robust per-transit clipping: drop CCDs deviating > clip_ccd * error from transit median
        dev = a.w - a.groupby('transit').w.transform('median')
        a = a[np.abs(dev) < clip_ccd * np.maximum(a.e, 1e-3) + 0.0]
    e = a.e.values.copy()
    if add_excess:
        e = np.sqrt(e ** 2 + m['excess'] ** 2)
    a = a.assign(e=e)
    if mode == 'ccd':
        if jitter:
            a = a.assign(e=np.sqrt(a.e ** 2 + jitter ** 2))
        return dict(t=a.t.values, w=a.w.values, e=a.e.values, psi=a.psi.values, fal=a.fal.values,
                    transit=a.transit.values), m
    g = []
    for k, s in a.groupby('transit'):
        wt = 1 / s.e.values ** 2
        g.append((s.t.mean(), np.sum(wt * s.w) / wt.sum(), np.sqrt(1 / wt.sum()), np.angle(np.mean(np.exp(1j * s.psi.values))), s.fal.iloc[0], k,
                  np.sqrt(np.sum(wt * (s.w - np.sum(wt * s.w) / wt.sum()) ** 2) / max(len(s) - 1, 1)), len(s)))
    g = np.array(g)
    g = g[np.argsort(g[:, 0])]
    e = np.sqrt(g[:, 2] ** 2 + jitter ** 2)
    return dict(t=g[:, 0], w=g[:, 1], e=e, psi=g[:, 3], fal=g[:, 4], transit=g[:, 5].astype(int),
                rchi_in=g[:, 6], nccd=g[:, 7]), m


def design(ad, shiftE=None, shiftN=None):
    s, c = np.sin(ad['psi']), np.cos(ad['psi'])
    dt = (ad['t'] - TREF) / 365.25
    cols = [s, c, ad['fal'], s * dt, c * dt]
    if shiftE is not None:
        cols.append(shiftE * s + shiftN * c)
    return np.array(cols).T


def wls(X, y, e):
    w = 1 / e
    Xw = X * w[:, None]; yw = y * w
    C = np.linalg.inv(Xw.T @ Xw)
    b = C @ Xw.T @ yw
    r = yw - Xw @ b
    return b, C, float(r @ r), r


def fit_thetaE(ad, uE, uN):
    """uE,uN: source-rel-lens trajectory at ad['t'].  Returns dict with signed theta_E."""
    sE, sN = centroid_shift(uE, uN)
    X0 = design(ad)
    b0, C0, chi0, _ = wls(X0, ad['w'], ad['e'])
    X = design(ad, sE, sN)
    b, C, chi, r = wls(X, ad['w'], ad['e'])
    return dict(thetaE=b[5], sig=np.sqrt(C[5, 5]), chi2=chi, chi2_null=chi0, dchi2=chi0 - chi,
                n=len(ad['t']), dof=len(ad['t']) - 6, par=b[:5], parerr=np.sqrt(np.diag(C)[:5]), resid=r)


def traj_from(p, ad_t, ra, dec, t0par):
    """p = (t0,u0,tE,piN,piE) -> trajectory at times."""
    return traj(ad_t, p[0], p[1], p[2], p[3], p[4], ra, dec, t0par)

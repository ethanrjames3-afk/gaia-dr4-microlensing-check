"""Independent photometric point-lens fits (G band, optional BP/RP) with/without parallax."""
import numpy as np
from scipy.optimize import least_squares
from rt_core import *


def phot_data(sid, bands=('g',), drop_idx=None, clip=None):
    ph = load_photometry(sid).sort_values('g_obs_time').reset_index(drop=True)
    t = ph.g_obs_time.values
    ph['visit'] = np.r_[0, np.cumsum(np.diff(t) > 5)]
    out = []
    for b in bands:
        tt = ph[f'{b}_obs_time'].values; f = ph[f'{b}_flux'].values; e = ph[f'{b}_flux_error'].values
        ok = np.isfinite(tt) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        if drop_idx is not None:
            ok &= ~np.isin(np.arange(len(ph)), drop_idx)
        out.append(dict(band=b, t=tt[ok], f=f[ok], e=e[ok], visit=ph.visit.values[ok], idx=np.arange(len(ph))[ok]))
    return out, ph


class PhotModel:
    """params: t0,u0,tE,piN,piE  (+ per-band F0, fs linear; solved by weighted LSQ)
    fs handling: 'free' (linear, unconstrained), float (fixed), or (lo,hi) clipped.
    baseline drift: 'none' | 'linear' | 'seasonal' (extra linear terms, per band)."""

    def __init__(self, data, ra, dec, t0par, parallax=True, fs=1.0, drift='none', escale=1.0):
        self.d = data; self.ra = ra; self.dec = dec; self.t0par = t0par
        self.parallax = parallax; self.fs = fs; self.drift = drift; self.escale = escale

    def design(self, b, A):
        t = b['t']
        cols = []
        if self.fs == 'free':
            cols += [A, np.ones_like(t)]  # F0*fs*A + F0*(1-fs) -> a*A + c
        else:
            fs = self.fs
            cols += [fs * A + 1 - fs]
        if self.drift in ('linear', 'linsea'):
            cols.append((t - 2700) / 1000.)
        if self.drift in ('seasonal', 'linsea'):
            cols += [np.sin(2 * np.pi * t / 365.25), np.cos(2 * np.pi * t / 365.25)]
        return np.array(cols).T

    def resid(self, p, ret_lin=False):
        t0, u0, tE = p[:3]
        piN, piE = (p[3], p[4]) if self.parallax else (0.0, 0.0)
        if tE <= 0:
            return np.full(sum(len(b['t']) for b in self.d), 1e6)
        res = []; lins = []
        for b in self.d:
            uE, uN = traj(b['t'], t0, u0, tE, piN, piE, self.ra, self.dec, self.t0par)
            A = magnif(np.hypot(uE, uN))
            X = self.design(b, A)
            w = 1 / (b['e'] * self.escale)
            c, *_ = np.linalg.lstsq(X * w[:, None], b['f'] * w, rcond=None)
            if self.fs == 'free' and isinstance(getattr(self, 'fsbounds', None), tuple):
                lo, hi = self.fsbounds
                F0 = c[0] + c[1]; fs = c[0] / F0 if F0 != 0 else 1
                if not (lo <= fs <= hi):
                    best = None
                    for fsb in (lo, hi):
                        X1 = np.column_stack([fsb * A + 1 - fsb] + [X[:, k] for k in range(2, X.shape[1])])
                        c1, *_ = np.linalg.lstsq(X1 * w[:, None], b['f'] * w, rcond=None)
                        rr = (b['f'] - X1 @ c1) * w
                        if best is None or rr @ rr < best[0]:
                            best = (rr @ rr, np.r_[c1[0] * fsb, c1[0] * (1 - fsb), c1[1:]])
                    c = best[1]
            res.append((b['f'] - X @ c) * w); lins.append(c)
        r = np.concatenate(res)
        return (r, lins) if ret_lin else r

    def chi2(self, p):
        r = self.resid(p); return float(r @ r)

    def fit(self, p0, fixed=None):
        """fixed: dict index->value to hold fixed (e.g. pi components for grid profiles)."""
        p0 = np.array(p0, float)
        free = [i for i in range(len(p0)) if not (fixed and i in fixed)]
        def f(q):
            p = p0.copy(); p[free] = q
            if fixed:
                for i, v in fixed.items(): p[i] = v
            return self.resid(p)
        r = least_squares(f, p0[free], x_scale='jac', method='lm', max_nfev=4000)
        p = p0.copy(); p[free] = r.x
        if fixed:
            for i, v in fixed.items(): p[i] = v
        return p, float(r.fun @ r.fun)


def multistart(model, cat, nstart=None):
    """Fits from several starts; returns list of (chi2, params) local minima, distinct."""
    t0c = cat['paczynski0_tmax']; tEc = cat['paczynski0_te']; u0c = abs(cat['paczynski0_u0'])
    sols = []
    starts = []
    for s in (+1, -1):
        if model.parallax:
            for ang in np.deg2rad(np.arange(0, 360, 45)):
                for pm in (0.05, 0.2, 0.5):
                    starts.append([t0c, s * u0c, tEc, pm * np.cos(ang), pm * np.sin(ang)])
        else:
            starts.append([t0c, s * u0c, tEc, 0, 0])
    for st in starts:
        try:
            p, c = model.fit(st)
        except Exception:
            continue
        sols.append((c, p))
    sols.sort(key=lambda x: x[0])
    uniq = []
    for c, p in sols:
        if not any(abs(c - c2) < 0.05 and np.allclose(p[:5], p2[:5], atol=2e-3, rtol=2e-2) for c2, p2 in uniq):
            uniq.append((c, p))
    return uniq

"""Red-team core: independent loaders, ephemeris, microlensing models.
Written from scratch; does not import any existing project module."""
import numpy as np, pandas as pd, os, re

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
RAW = os.path.join(ROOT, 'data', 'gaia_ml', 'epoch', 'raw')
CAT = os.path.join(ROOT, 'data', 'gaia_ml', 'raw', 'vari_microlensing_dr4.csv')
OUT = os.path.join(ROOT, 'results', 'gaia_ml', 'redteam')
EVENT = 4511290951726598656
CONTROL = 5860179620698137600
KAPPA = 8.144  # mas / Msun


def _arr(s, dtype=float):
    if isinstance(s, float) and np.isnan(s):
        return None
    s = str(s).strip().strip('()')
    if dtype is bool:
        return np.array([x.strip().lower() == 'true' for x in s.split(',')])
    return np.array([float(x) if x.strip().lower() != 'nan' else np.nan for x in s.split(',')])


def load_astrometry(sid):
    d = pd.read_csv(os.path.join(RAW, str(sid), 'epoch_astrometry.dat'))
    rows = []
    for k, r in d.iterrows():
        t = _arr(r['obs_time_tcb']) / 86400e9
        w = _arr(r['centroid_pos_al'])
        e = _arr(r['centroid_pos_error_al'])
        u = _arr(r['used_by_agis_al'], bool)
        psi = np.deg2rad(_arr(r['scan_pos_angle']))
        for j in range(len(t)):
            rows.append(dict(transit=k, transit_id=r['transit_id'], ccd=j, t=t[j], w=w[j], e=e[j],
                             used=bool(u[j]), psi=psi[j], fal=r['parallax_factor_al'], fac=r['parallax_factor_ac'],
                             blended=bool(r['blended']), multipeak=bool(r['multipeak']),
                             gmag=r['g_mag'], excess=r['agis_source_excess_noise']))
    df = pd.DataFrame(rows)
    df = df[np.isfinite(df.w) & np.isfinite(df.e) & np.isfinite(df.t)].reset_index(drop=True)
    meta = dict(ra0=float(d.ra0.iloc[0]), dec0=float(d.dec0.iloc[0]), excess=float(d.agis_source_excess_noise.iloc[0]))
    return df, meta


def load_photometry(sid):
    d = pd.read_csv(os.path.join(RAW, str(sid), 'epoch_photometry_gaiadm.csv'))
    return d


def load_cat(sid):
    d = pd.read_csv(CAT)
    return d[d.source_id == sid].iloc[0]


# ---------------- ephemeris (low-precision Sun, Astronomical Almanac) -------------
J2010_JD = 2455197.5


def sun_geo_equ(tday):
    """Geocentric equatorial (ICRS-ish) Sun vector in AU; tday = days since J2010.0 (JD 2455197.5)."""
    jd = np.asarray(tday) + J2010_JD
    n = jd - 2451545.0
    L = np.deg2rad((280.460 + 0.9856474 * n) % 360)
    g = np.deg2rad((357.528 + 0.9856003 * n) % 360)
    lam = L + np.deg2rad(1.915) * np.sin(g) + np.deg2rad(0.020) * np.sin(2 * g)
    eps = np.deg2rad(23.439 - 4e-7 * n)
    R = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g)
    return np.array([R * np.cos(lam), R * np.cos(eps) * np.sin(lam), R * np.sin(eps) * np.sin(lam)])


_PCACHE = {}


def parallax_disp(tday, ra, dec, scale=1.01):
    tday = np.atleast_1d(np.asarray(tday, float))
    key = (tday.tobytes(), ra, dec, scale)
    if key in _PCACHE:
        return _PCACHE[key]
    r = _parallax_disp(tday, ra, dec, scale)
    if len(_PCACHE) < 5000:
        _PCACHE[key] = r
    return r


def _parallax_disp(tday, ra, dec, scale=1.01):
    """Apparent parallactic displacement direction (E,N) per unit parallax: the star appears
    displaced toward the Sun's projected direction. scale ~1.01 for Gaia at L2."""
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    S = sun_geo_equ(tday) * scale
    eE = np.array([-np.sin(a), np.cos(a), 0.0])
    eN = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return eE @ S, eN @ S


# ---------------- microlensing --------------------------------------------------
def traj(t, t0, u0, tE, piN, piEe, ra, dec, t0par=None):
    """Geocentric-frame (fixed t0par) trajectory of SOURCE relative to LENS in Einstein units,
    components (E, N).  Convention (Gould 2004): pi_E vector is parallel to the lens-source
    relative proper motion mu_rel = mu_L - mu_S. Source rel. to lens moves along -pi_E_hat.
    u0 > 0 : lens passes to the right of the source ... we simply define
    u_vec = -tau * e_mu + u0 * e_perp ,  e_perp = e_mu rotated by +90 deg (E->N).
    Parallax: the lens is displaced by pi_rel * p(t) relative to the source (closer object
    moves more), so source-rel-lens shifts by -pi_E * (p(t) - p(t0par) - pdot(t0par)(t-t0par))."""
    if t0par is None:
        t0par = t0
    piE = np.hypot(piN, piEe)
    if piE == 0:
        eE, eN = 0.0, 1.0  # arbitrary direction (N); caller can rotate via phi
    else:
        eE, eN = piEe / piE, piN / piE
    tau = (t - t0) / tE
    # e_mu = (eE,eN); e_perp = rotate +90 deg in (E,N) plane: (-eN, eE)
    uE = -tau * eE + u0 * (-eN)
    uN = -tau * eN + u0 * (eE)
    if piE > 0:
        pE, pN = parallax_disp(t, ra, dec)
        h = 0.5
        pE0, pN0 = parallax_disp(np.array([t0par]), ra, dec)
        pEp, pNp = parallax_disp(np.array([t0par + h]), ra, dec)
        pEm, pNm = parallax_disp(np.array([t0par - h]), ra, dec)
        dpE = (pEp - pEm) / (2 * h); dpN = (pNp - pNm) / (2 * h)
        DE = pE - pE0 - dpE * (t - t0par)
        DN = pN - pN0 - dpN * (t - t0par)
        # projected shift: the vector -|pi_E| * D (D is the 2D parallactic displacement on sky)
        uE = uE - piE * DE
        uN = uN - piE * DN
    return uE, uN


def traj_phi(t, t0, u0, tE, phi):
    """No-parallax trajectory with direction of mu_rel at position angle phi (E of N)."""
    eE, eN = np.sin(phi), np.cos(phi)
    tau = (t - t0) / tE
    return -tau * eE - u0 * eN, -tau * eN + u0 * eE


def magnif(u):
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def centroid_shift(uE, uN):
    """Shift of source image (unblended, dark lens) per unit theta_E, away from lens."""
    u2 = uE * uE + uN * uN
    return uE / (u2 + 2), uN / (u2 + 2)

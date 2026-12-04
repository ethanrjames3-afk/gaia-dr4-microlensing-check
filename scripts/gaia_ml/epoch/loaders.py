"""Readers for the DR4 DataLink CSV products (DATAMODEL_STANDARD).
Array-valued cells look like "(a, b, c)". Contents are treated as data only."""
import numpy as np
import pandas as pd

NS_PER_DAY = 86400e9


def arr(cell, dtype=float):
    if not isinstance(cell, str):
        return np.array([cell], dtype=float) if dtype is float else np.array([cell])
    s = cell.strip().strip("()")
    if not s:
        return np.array([], dtype=dtype)
    items = [x.strip() for x in s.split(",")]
    if dtype is bool:
        return np.array([x.lower() == "true" for x in items])
    if dtype is int:
        return np.array([int(x) for x in items], dtype=np.int64)
    return np.array([float(x) for x in items])


def load_ast_ccd(path):
    """One row per CCD measurement."""
    d = pd.read_csv(path)
    rows = []
    for _, r in d.iterrows():
        tt = arr(r.obs_time_tcb, int)
        al = arr(r.centroid_pos_al)
        er = arr(r.centroid_pos_error_al)
        psi = arr(r.scan_pos_angle)
        fl = arr(r.ccd_proc_flags, int)
        ag = arr(r.used_by_agis_al, bool)
        n = len(al)
        for k in range(n):
            rows.append(dict(transit_id=r.transit_id, ccd=k, t_tcb_ns=tt[k], al=al[k], err=er[k],
                             psi_deg=psi[k], flag=fl[k], agis=ag[k],
                             bary_ns=r.obs_time_bary_corr, pAL=r.parallax_factor_al,
                             pAC=r.parallax_factor_ac, tproc=r.transit_proc_flags,
                             tacq=r.transit_acq_flags, blended=r.blended, multipeak=r.multipeak,
                             ra0=r.ra0, dec0=r.dec0, gmag=r.g_mag))
    return pd.DataFrame(rows)


def mad_sigma(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def transits_dpac(ccd, min_ccd=5, clip=3.0, flags_ok=(0, 8192), need_pf=True,
                  iterative=False, mad_scale=1.0):
    """DPAC-like normal points (doc 15.11.2): keep flag 0/8192, finite, err>0;
    3-sigma MAD clip within transit; >=5 CCDs; inverse-variance mean.
    Returns DataFrame, plus counts of what was dropped."""
    out, drop = [], dict(no_pf=0, few_ccd=0)
    for tid, g in ccd.groupby("transit_id", sort=False):
        ok = g.flag.isin(flags_ok) & np.isfinite(g.al) & np.isfinite(g.err) & (g.err > 0)
        g = g[ok]
        if need_pf and not np.isfinite(g.pAL.iloc[0] if len(g) else np.nan):
            drop["no_pf"] += 1; continue
        if len(g) == 0:
            drop["few_ccd"] += 1; continue
        for _it in range(20 if iterative else 1):
            x = g.al.values
            s = mad_sigma(x) * mad_scale
            if not s > 0:
                break
            keep = np.abs(x - np.median(x)) <= clip * s
            if keep.all():
                break
            g = g[keep]
        if len(g) < min_ccd:
            drop["few_ccd"] += 1; continue
        w = 1 / g.err.values ** 2
        mean = np.sum(w * g.al.values) / np.sum(w)
        sig = 1 / np.sqrt(np.sum(w))
        chi2_in = np.sum(w * (g.al.values - mean) ** 2)
        tbar = np.mean(g.t_tcb_ns.values.astype(float))
        out.append(dict(transit_id=tid, t=(tbar + g.bary_ns.iloc[0]) / NS_PER_DAY,
                        t_nobary=tbar / NS_PER_DAY,
                        w=mean, sig=sig, nccd=len(g), chi2_in=chi2_in,
                        psi=np.radians(np.mean(g.psi_deg.values)),
                        pAL=g.pAL.iloc[0], pAC=g.pAC.iloc[0], tproc=g.tproc.iloc[0],
                        agis_frac=float(np.mean(g.agis.values)),
                        blended=g.blended.iloc[0], multipeak=g.multipeak.iloc[0]))
    return pd.DataFrame(out).sort_values("t").reset_index(drop=True), drop


def load_phot(path):
    """Returns G-band FoV light curve DataFrame (t, mag, err, flags)."""
    d = pd.read_csv(path)
    return d

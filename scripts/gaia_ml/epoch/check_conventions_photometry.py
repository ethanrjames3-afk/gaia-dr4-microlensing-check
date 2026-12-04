"""Catalogue level-2 parameters on our light curves: heliocentric vs geocentric (t0_parallax) reading (run from project folder)."""
import sys; sys.path.insert(0,'scripts/gaia_ml/epoch')
import numpy as np, pandas as pd, mlcore as mc, fits
from refit_photometry import load_lc
from refit_astrometry import catalogue, EVENTS
g=pd.read_csv('data/gaia_ml/raw/ml_gaia_source.csv')
import os
for name,sid in EVENTS:
    if not os.path.exists(f'data/gaia_ml/epoch/raw/{sid}/epoch_photometry_gaiadm.csv'): continue
    r0=catalogue(sid); gs=g[g.source_id==sid].iloc[0]
    t,mag,s0,_=load_lc(sid); sig=np.hypot(s0,0.0043)
    PN,PE=mc.parallax_NE(t,gs.ra,gs.dec,1.01)
    p=dict(tmax=r0.paczynski2_tmax,u0=r0.paczynski2_u0,tE=r0.paczynski2_te,piN=r0.paczynski2_parallax_north,piE=r0.paczynski2_parallax_east)
    def c2(uN,uE):
        A=mc.magnification(np.hypot(uN,uE)); m=-2.5*np.log10(A); w=1/sig**2
        m0=np.sum(w*(mag-m))/np.sum(w); return np.sum(((mag-m-m0)/sig)**2)
    uN,uE=mc.traj_helio(t,p['tmax'],p['u0'],p['tE'],p['piN'],p['piE'],PN,PE)
    out={'helio':c2(uN,uE)}
    t0=r0.paczynski2_t0_parallax+2450000-2455197.5
    h=0.5
    f=lambda x: mc.parallax_NE(x,gs.ra,gs.dec,1.01)
    P0=np.array(f(t0)); Pd=(np.array(f(t0+h))-np.array(f(t0-h)))/(2*h)
    for sgn in (1,-1):
        qN=sgn*(PN-P0[0]-(t-t0)*Pd[0]); qE=sgn*(PE-P0[1]-(t-t0)*Pd[1])
        uN,uE=mc.traj_helio(t,p['tmax'],p['u0'],p['tE'],p['piN'],p['piE'],qN,qE)
        out[f'geo q sign{sgn}']=c2(uN,uE)
    for dt in (-0.5,-0.3,0.3,0.5):
        uN,uE=mc.traj_helio(t,p['tmax']+dt,p['u0'],p['tE'],p['piN'],p['piE'],PN,PE); out[f'helio tmax{dt:+}']=c2(uN,uE)
    print(name, len(t), {k:round(v,1) for k,v in out.items()})

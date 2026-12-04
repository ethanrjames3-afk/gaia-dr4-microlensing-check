"""Scan-angle systematic test: add sin(2psi), cos(2psi), const columns (a fixed-offset companion/PSF asymmetry signature)."""
import sys, json; sys.path.insert(0,'.')
from rt_astro import *
out={}
for sid in (EVENT, CONTROL):
    AS=json.load(open(os.path.join(OUT,f'astro_{sid}.json'))); PH=json.load(open(os.path.join(OUT,f'phot_{sid}.json')))
    P=np.array(AS['phot_best']); _,m=load_astrometry(sid); ad,_=astro_data(sid,'ccd')
    uE,uN=traj_from(P,ad['t'],m['ra0'],m['dec0'],PH['t0par']); sE,sN=centroid_shift(uE,uN)
    s,c=np.sin(ad['psi']),np.cos(ad['psi'])
    X=np.column_stack([design(ad), np.sin(2*ad['psi']), np.cos(2*ad['psi']), np.ones_like(s), sE*s+sN*c])
    b,C,chi,_=wls(X,ad['w'],ad['e']); b0,C0,chi0,_=wls(X[:,:-1],ad['w'],ad['e'])
    out[str(sid)]=dict(thetaE=float(b[-1]),sig=float(np.sqrt(C[-1,-1])),dchi2=float(chi0-chi),scan_terms=b[5:8].tolist(),scan_err=np.sqrt(np.diag(C))[5:8].tolist())
    print(sid,out[str(sid)])
json.dump(out,open(os.path.join(OUT,'scanterm.json'),'w'),indent=1)

"""Diagnose the fs in [0.3,1] joint solutions: fs, photocentre vector, chi2 split, at fixed masses.
Also blend-geometry variants: unrelated blend (free photocentre), blend coincident with source (no photocentre), blend = lens."""
import sys, json; sys.path.insert(0,'.')
from rt_phot import *
from rt_astro import *
from scipy.optimize import least_squares
sid=EVENT; cat=load_cat(sid); _,m=load_astrometry(sid); RA,DEC=m['ra0'],m['dec0']
PH=json.load(open(os.path.join(OUT,f'phot_{sid}.json'))); T0PAR=PH['t0par']
dG,_=phot_data(sid); ad,_=astro_data(sid,'transit')
s_,c_=np.sin(ad['psi']),np.cos(ad['psi']); w=1/ad['e']
pm=PhotModel(dG,RA,DEC,T0PAR,parallax=True); pm.fs='free'; pm.fsbounds=(0.3,1.0)
def pieces(p,M,geom):
    r_,l=pm.resid(p,True); cc=l[0]; F0=cc[0]+cc[1]; fs=cc[0]/F0
    uE,uN=traj_from(p,ad['t'],RA,DEC,T0PAR); u2=uE**2+uN**2; A=magnif(np.sqrt(u2)); den=fs*A+1-fs
    th=M*KAPPA*np.hypot(p[3],p[4]); X=design(ad)
    if geom=='lens':
        tm=((fs*A*uE/(u2+2)-(1-fs)*uE)*s_+(fs*A*uN/(u2+2)-(1-fs)*uN)*c_)/den
    else:
        tm=fs*A/den*(uE*s_+uN*c_)/(u2+2)
        if geom=='unrelated' and fs<0.999:
            h=fs*A/den; X=np.column_stack([X,h*s_,h*c_])
    y=ad['w']-th*tm; b,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=None); ra=(y-X@b)*w
    return r_,ra,fs,b
out={}
for geom in ('unrelated','coincident','lens'):
    for k,v in PH['fits']['fs1']['par'].items():
        p0=np.array(v['p']); sgn=np.sign(p0[1]); prev=p0
        rows=[]
        for M in (1.4,2.0,3.0,4.0,5.4,7.0):
            f=lambda q: (np.full(len(dG[0]['t'])+len(ad['t']),1e3) if (q[2]<=1 or np.sign(q[1])!=sgn) else np.concatenate(pieces(q,M,geom)[:2]))
            best=None
            for st in (prev,p0):
                r=least_squares(f,st,method='lm',x_scale='jac',max_nfev=3000); c=float(r.fun@r.fun)
                if best is None or c<best[0]: best=(c,r.x)
            prev=best[1]; rp,ra,fs,b=pieces(best[1],M,geom)
            rows.append(dict(M=M,chi2=best[0],chi2_phot=float(rp@rp),chi2_ast=float(ra@ra),fs=float(fs),piE=float(np.hypot(best[1][3],best[1][4])),u0=float(best[1][1]),tE=float(best[1][2]),
                             photocentre_mas=(b[5:7].tolist() if len(b)>5 else None)))
        out[f'{geom}_{k}']=rows
gmin=min(r['chi2'] for v in out.values() for r in v)
for k,v in out.items():
    print(k); [print('  ',{a:(round(x,3) if isinstance(x,float) else x) for a,x in r.items()}) for r in v]
json.dump(out,open(os.path.join(OUT,'blend_diag.json'),'w'),indent=1,default=float)

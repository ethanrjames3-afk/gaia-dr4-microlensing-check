"""u0pos/u0neg with fs in [0.3,1] and blend offset bounded |dE|,|dN|<=DMAX: fs, offset, blend G mag."""
import sys, json; sys.path.insert(0,'.')
from rt_phot import *
from rt_astro import *
from scipy.optimize import least_squares, lsq_linear
sid=EVENT; cat=load_cat(sid); _,m=load_astrometry(sid); RA,DEC=m['ra0'],m['dec0']
PH=json.load(open(os.path.join(OUT,f'phot_{sid}.json'))); T0PAR=PH['t0par']
dG,_=phot_data(sid); ad,_=astro_data(sid,'transit')
s_,c_=np.sin(ad['psi']),np.cos(ad['psi']); w=1/ad['e']
pm=PhotModel(dG,RA,DEC,T0PAR,parallax=True); pm.fs='free'; pm.fsbounds=(0.3,1.0)
out={}
for DMAX in (50.,100.,200.):
  for k,v in PH['fits']['fs1']['par'].items():
    p0=np.array(v['p']); sgn=np.sign(p0[1]); prev=p0
    for M in (2.0,3.0,3.7,5.4):
        def pieces(p):
            r_,l=pm.resid(p,True); cc=l[0]; F0=cc[0]+cc[1]; fs=cc[0]/F0
            uE,uN=traj_from(p,ad['t'],RA,DEC,T0PAR); u2=uE**2+uN**2; A=magnif(np.sqrt(u2)); den=fs*A+1-fs
            th=M*KAPPA*np.hypot(p[3],p[4]); X=design(ad); tm=fs*A/den*(uE*s_+uN*c_)/(u2+2); h=fs*A/den
            y=ad['w']-th*tm
            if fs<0.999:
                X=np.column_stack([X,h*s_,h*c_]); lo=np.r_[np.full(5,-np.inf),-DMAX,-DMAX]
                b=lsq_linear(X*w[:,None],y*w,bounds=(lo,-lo)).x
            else:
                b,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)
            return r_,(y-X@b)*w,fs,b
        f=lambda q:(np.full(len(dG[0]['t'])+len(ad['t']),1e3) if (q[2]<=1 or np.sign(q[1])!=sgn) else np.concatenate(pieces(q)[:2]))
        best=None
        for st in (prev,p0):
            r=least_squares(f,st,method='lm',x_scale='jac',max_nfev=3000); c=float(r.fun@r.fun)
            if best is None or c<best[0]: best=(c,r.x)
        prev=best[1]; rp,ra,fs,b=pieces(best[1])
        d=b[5:7] if len(b)>5 else np.zeros(2)
        rec=dict(DMAX=DMAX,branch=k,M=M,chi2=best[0],chi2_phot=float(rp@rp),chi2_ast=float(ra@ra),fs=float(fs),d_mas=d.tolist(),blendG=float(18.51-2.5*np.log10(max(1-fs,1e-6))))
        out[f'{DMAX}_{k}_{M}']=rec; print({a:(round(x,2) if isinstance(x,float) else x) for a,x in rec.items()})
json.dump(out,open(os.path.join(OUT,'blend_diag2.json'),'w'),indent=1,default=float)

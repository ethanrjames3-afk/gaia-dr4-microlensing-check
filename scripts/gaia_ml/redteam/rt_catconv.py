"""Test whether DPAC paczynski2 parameters are heliocentric-frame in my sign convention."""
import sys, json; sys.path.insert(0,'.')
from rt_phot import *
def traj_helio(t,t0,u0,tE,piN,piE,ra,dec,sgn=1):
    pm=np.hypot(piN,piE); eE,eN=piE/pm,piN/pm
    tau=(t-t0)/tE
    pE,pN=parallax_disp(t,ra,dec)
    return -tau*eE-u0*eN - sgn*pm*pE, -tau*eN+u0*eE - sgn*pm*pN
out={}
for sid in [EVENT,CONTROL]:
    cat=load_cat(sid); _,m=load_astrometry(sid)
    d,_=phot_data(sid,('g',)); b=d[0]
    res={}
    for sN,sE,su,sg in [(a,bb,c,s) for a in (1,-1) for bb in (1,-1) for c in (1,-1) for s in (1,-1)]:
        uE,uN=traj_helio(b['t'],cat.paczynski2_tmax,su*cat.paczynski2_u0,cat.paczynski2_te,sN*cat.paczynski2_parallax_north,sE*cat.paczynski2_parallax_east,m['ra0'],m['dec0'],sg)
        A=magnif(np.hypot(uE,uN)); w=1/b['e']; F0=np.sum(w*w*A*b['f'])/np.sum(w*w*A*A)
        res[f'{sN},{sE},{su},{sg}']=float(np.sum(((b['f']-F0*A)*w)**2))
    best=sorted(res.items(),key=lambda x:x[1])[:4]
    print(sid,best); out[str(sid)]=best
json.dump(out,open('../../../results/gaia_ml/redteam/catconv.json','w'),indent=1)

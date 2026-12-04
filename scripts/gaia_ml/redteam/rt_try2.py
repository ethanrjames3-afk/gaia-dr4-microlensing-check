import sys; sys.path.insert(0,'.')
from rt_phot import *
from rt_astro import *
for sid in [EVENT, CONTROL]:
    cat=load_cat(sid); _,m=load_astrometry(sid); t0par=cat['paczynski0_tmax']
    d,_=phot_data(sid,('g',))
    M=PhotModel(d,m['ra0'],m['dec0'],t0par,parallax=True,fs=1.0)
    sols=multistart(M,cat)[:2]
    Mn=PhotModel(d,m['ra0'],m['dec0'],t0par,parallax=False,fs=1.0)
    pn=multistart(Mn,cat)[0][1]
    for mode in ['ccd','transit']:
        for exc in [False,True]:
            ad,_=astro_data(sid,mode=mode,add_excess=exc)
            print(sid,mode,'excess',exc,'n',len(ad['t']))
            for c,p in sols:
                uE,uN=traj_from(p,ad['t'],m['ra0'],m['dec0'],t0par)
                r=fit_thetaE(ad,uE,uN)
                print('  phot chi2 %.1f u0 %.3f piE %.3f  thetaE %.3f +- %.3f  dchi2 %.1f chi2 %.1f/%d  par'%(c,p[1],np.hypot(p[3],p[4]),r['thetaE'],r['sig'],r['dchi2'],r['chi2'],r['dof']),np.round(r['par'],3))
            # phi scan, no parallax
            best=[]
            for phi in np.deg2rad(np.arange(0,360,15)):
                for su in (1,-1):
                    uE,uN=traj_phi(ad['t'],pn[0],su*pn[1],pn[2],phi)
                    r=fit_thetaE(ad,uE,uN); best.append((r['chi2'],np.rad2deg(phi),su,r['thetaE'],r['sig']))
            best.sort(); print('  phi-scan best', [tuple(np.round(b,2)) for b in best[:3]], 'worst',tuple(np.round(best[-1],2)))

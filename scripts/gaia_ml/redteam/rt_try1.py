import sys; sys.path.insert(0,'.')
from rt_phot import *
for sid in [EVENT, CONTROL]:
    cat=load_cat(sid); _,m=load_astrometry(sid)
    for bands in [('g',),('g','bp','rp')]:
        d,_=phot_data(sid,bands)
        n=sum(len(b['t']) for b in d)
        t0par=cat['paczynski0_tmax']
        for par in (False,True):
            for fs in (1.0,'free'):
                M=PhotModel(d,m['ra0'],m['dec0'],t0par,parallax=par,fs=fs)
                sols=multistart(M,cat)
                print(sid,bands,'n',n,'par',par,'fs',fs)
                for c,p in sols[:4]:
                    r,l=M.resid(p,True)
                    print('   chi2 %.2f'%c, np.round(p,4), 'piE=%.4f'%np.hypot(p[3],p[4]) if par else '', [np.round(x,1) for x in l])
        # catalogue params under my convention
        p=[cat.paczynski2_tmax,cat.paczynski2_u0,cat.paczynski2_te,cat.paczynski2_parallax_north,cat.paczynski2_parallax_east]
        M=PhotModel(d,m['ra0'],m['dec0'],t0par,parallax=True,fs=1.0)
        for sN,sE,su in [(1,1,1),(-1,-1,1),(1,1,-1),(-1,-1,-1),(1,-1,1),(-1,1,1),(1,-1,-1),(-1,1,-1)]:
            q=[p[0],su*p[1],p[2],sN*p[3],sE*p[4]]
            print('   cat params signs',sN,sE,su,'chi2 %.2f'%M.chi2(q))

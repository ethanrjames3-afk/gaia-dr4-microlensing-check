"""Template convention checks vs catalogue: stored/mirrored u0, P flipped, pi_E flipped, no parallax (run from project folder)."""
import sys; sys.path.insert(0,'scripts/gaia_ml/epoch')
import numpy as np, pandas as pd, loaders as L, fits, mlcore as mc
v=pd.read_csv('data/gaia_ml/raw/vari_microlensing_dr4.csv')
K=['delta_ra_source','delta_dec_source','varpi_source','pmra_source','pmdec_source','einstein_radius']
for sid in [5860179620698137600,4511290951726598656,4258874624245218304,4050046339277832832,4043504794840743040,4040806872563108736]:
    r0=v[v.source_id==sid].iloc[0]
    cx=np.array([r0['paczynski3_'+k] for k in K]); ce=np.array([r0['paczynski3_'+k+'_error'] for k in K])
    Ncat=round(r0.paczynski3_chi2/r0.paczynski3_chi2_dof)+6
    c=L.load_ast_ccd(f'data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat')
    out=[]
    for sel in ('doc','agis'):
        tr,_=L.transits_dpac(c if sel=='doc' else c[c.agis])
        psi=tr.psi.values
        PN=np.cos(psi)*tr.pAL.values+np.sin(psi)*tr.pAC.values; PE=np.sin(psi)*tr.pAL.values-np.cos(psi)*tr.pAC.values
        base=dict(t=tr.t.values,psi=psi,pAL=tr.pAL.values,w=tr.w.values,sig=tr.sig.values)
        p=dict(tmax=r0.paczynski2_tmax,u0=r0.paczynski2_u0,tE=r0.paczynski2_te,piN=r0.paczynski2_parallax_north,piE=r0.paczynski2_parallax_east)
        print(f"{sid} {sel} N={len(tr)} (cat {Ncat}) cat th={cx[5]:.3f}+-{ce[5]:.4f} c2={r0.paczynski3_chi2_dof:.3f} u0={p['u0']:.3f} flagneg={r0.paczynski3_flag_negative}")
        variants={'stored':(p,PN,PE),'u0 mirrored':(dict(p,u0=-p['u0']),PN,PE),'P flipped':(p,-PN,-PE),'piE flipped':(dict(p,piN=-p['piN'],piE=-p['piE']),PN,PE),'no parallax':(dict(p,piN=0,piE=0),PN,PE)}
        for name,(q,pn,pe) in variants.items():
            a=dict(base,PN=pn,PE=pe)
            r=fits.fit_ast(a,2739.375,q)
            print(f"   {name:12s} th={r['x'][5]:7.3f}+-{r['err'][5]:.4f} errratio={r['err'][5]/ce[5]:.4f} pull={(r['x'][5]-cx[5])/ce[5]:6.2f} c2={r['chi2dof']:.3f} 5p-err-ratio={np.round(r['err'][:5]/ce[:5],3)}")

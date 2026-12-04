"""Normal-point recipe search against the catalogue transit counts and theta (run from project folder)."""
import sys; sys.path.insert(0,'scripts/gaia_ml/epoch')
import numpy as np, pandas as pd, loaders as L, fits
v=pd.read_csv('data/gaia_ml/raw/vari_microlensing_dr4.csv')
K=['delta_ra_source','delta_dec_source','varpi_source','pmra_source','pmdec_source','einstein_radius']
IDS=[5860179620698137600,4511290951726598656,4258874624245218304,4050046339277832832,4043504794840743040,4040806872563108736]
C={sid:L.load_ast_ccd(f'data/gaia_ml/epoch/raw/{sid}/epoch_astrometry.dat') for sid in IDS}
recipes={}
for it in (False,True):
  for ms in (1.0,1/1.4826):
    for cl in (2.5,3.0):
      for mn in (5,6):
        for fl in ((0,8192),(0,)):
          recipes[(it,round(ms,3),cl,mn,fl)]=dict(iterative=it,mad_scale=ms,clip=cl,min_ccd=mn,flags_ok=fl)
rows=[]
for key,kw in recipes.items():
    nm=0; pulls=[]; c2r=[]; Ns=[]
    for sid in IDS:
        r0=v[v.source_id==sid].iloc[0]
        cx=np.array([r0['paczynski3_'+k] for k in K]); ce=np.array([r0['paczynski3_'+k+'_error'] for k in K])
        Ncat=round(r0.paczynski3_chi2/r0.paczynski3_chi2_dof)+6
        t,_=L.transits_dpac(C[sid],**kw)
        psi=t.psi.values
        a=dict(t=t.t.values,psi=psi,pAL=t.pAL.values,w=t.w.values,sig=t.sig.values,PN=np.cos(psi)*t.pAL.values+np.sin(psi)*t.pAC.values,PE=np.sin(psi)*t.pAL.values-np.cos(psi)*t.pAC.values)
        p=dict(tmax=r0.paczynski2_tmax,u0=r0.paczynski2_u0,tE=r0.paczynski2_te,piN=r0.paczynski2_parallax_north,piE=r0.paczynski2_parallax_east)
        r=fits.fit_ast(a,2739.375,p)
        Ns.append(len(t)-Ncat); pulls.append((r['x'][5]-cx[5])/ce[5]); c2r.append(r['chi2dof']/r0.paczynski3_chi2_dof)
    rows.append((sum(abs(np.array(Ns))),key,Ns,np.round(pulls,2),np.round(c2r,2)))
rows.sort(key=lambda z:(z[0],np.sum(np.array(z[3])**2)))
for z in rows[:12]: print(z)

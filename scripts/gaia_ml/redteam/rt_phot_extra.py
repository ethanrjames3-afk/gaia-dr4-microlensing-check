"""Extra photometric robustness: drop pairs of visits, worst case; catalogue no-parallax chi2 on G."""
import sys, json, itertools; sys.path.insert(0,'.')
from rt_phot import *
sid=EVENT; cat=load_cat(sid); _,m=load_astrometry(sid); T0PAR=float(cat.paczynski0_tmax)
dG,_=phot_data(sid); b=dG[0]
def run(mask):
    dd=[dict((k,(v[mask] if isinstance(v,np.ndarray) else v)) for k,v in b.items())]
    cn,pn=multistart(PhotModel(dd,m['ra0'],m['dec0'],T0PAR,parallax=False),cat)[0]
    sols=multistart(PhotModel(dd,m['ra0'],m['dec0'],T0PAR,parallax=True),cat)
    sols=[s for s in sols if abs(s[1][1])<3]
    c,p=sols[0]
    return dict(dchi2=cn-c, piE=float(np.hypot(p[3],p[4])), u0=float(p[1]), chi2=c)
out={}
vis=np.unique(b['visit'])
# event-window visits only (|t-2415|<300)
ev=[v for v in vis if abs(b['t'][b['visit']==v].mean()-2415)<300]
pairs=[]
for v1,v2 in itertools.combinations(ev,2):
    r=run(~np.isin(b['visit'],[v1,v2])); r['drop']=[int(v1),int(v2)]; pairs.append(r)
pairs.sort(key=lambda r:r['dchi2'])
out['drop_two_visits_worst5']=pairs[:5]
out['drop_14_and_16']=[r for r in pairs if r['drop']==[14,16]]
# no-parallax catalogue params on G
M=PhotModel(dG,m['ra0'],m['dec0'],T0PAR,parallax=False)
out['chi2_G_cat_paczynski0']=M.chi2([cat.paczynski0_tmax,cat.paczynski0_u0,cat.paczynski0_te,0,0])
out['note']='chi2_G of catalogue paczynski2 params in heliocentric frame = see catconv.json'
json.dump(out,open(os.path.join(OUT,'phot_extra.json'),'w'),indent=1,default=float)
print(json.dumps(out,indent=1,default=float))

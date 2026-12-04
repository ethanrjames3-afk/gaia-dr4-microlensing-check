"""Parse Tables 3 and 4 of Kruszynska et al. 2024 (A&A 692 A28, arXiv:2401.13759) from the saved text:
coordinates, and published lens mass, distance and PREDICTED Einstein radius of the Gaia DR3 dark-lens candidates.
Usage: python -I parse_k24.py k24_t4.txt k24.txt OUT.csv"""
import re, sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
cl = lambda s: s.replace("−", "-").replace("​", "").replace("∼", "~").replace("–", "–")
t = cl(open(sys.argv[1], encoding="utf-8", errors="replace").read())
k = cl(open(sys.argv[2], encoding="utf-8", errors="replace").read())
num = r"(\d+\.\d+)\s*-\s*(\d+\.\d+)\s*\+\s*(\d+\.\d+)"
opt = r"(?:" + num + r"|–)"
pat = re.compile(r"(\d{3})-G([+\-12]+)-?\s*(K2001|M2021|~\s*M\s*-\s*1)\s+" + r"\s+".join([num] * 6) + r"\s+" + opt + r"\s+" + opt + r"\s+(\d+\.\d+)")
rows = []
for m in pat.finditer(t):
    g = m.groups()
    v = [float(x) if x is not None else float("nan") for x in g[3:27]]
    q = lambda j: v[3 * j:3 * j + 3]
    rows.append(dict(ulens=g[0], solution="G" + g[1], prior=re.sub(r"\s", "", g[2]),
                     M=q(0)[0], M_lo=q(0)[1], M_hi=q(0)[2], DL=q(1)[0], DL_lo=q(1)[1], DL_hi=q(1)[2],
                     G_blend=q(3)[0], thetaE=q(4)[0], thetaE_lo=q(4)[1], thetaE_hi=q(4)[2], vt=q(7)[0], prob_dark=float(g[27])))
d = pd.DataFrame(rows)
co = {}
for m in re.finditer(r"(\d{3})-G\S*\s+(\d{2,3}\.\d{4})\s+(-?\s*\d{1,2}\.\d{4})\s", k):
    co.setdefault(m.group(1), (float(m.group(2)), float(m.group(3).replace(" ", ""))))
d["ra"] = d.ulens.map(lambda u: co.get(u, (float("nan"),) * 2)[0]); d["dec"] = d.ulens.map(lambda u: co.get(u, (float("nan"),) * 2)[1])
d.to_csv(sys.argv[3], index=False)
print(len(d), "rows;", d.ulens.nunique(), "events")
s = d.groupby("ulens").apply(lambda x: pd.Series(dict(n=len(x), ra=x.ra.iloc[0], dec=x.dec.iloc[0], M_lo=(x.M - x.M_lo).min(), M_hi=(x.M + x.M_hi).max(),
        thE_med_min=x.thetaE.min(), thE_med_max=x.thetaE.max(), thE_lo=(x.thetaE - x.thetaE_lo).min(), thE_hi=(x.thetaE + x.thetaE_hi).max(), prob_min=x.prob_dark.min())))
print(s.round(3).to_string())
print("coords found for:", sorted(co))

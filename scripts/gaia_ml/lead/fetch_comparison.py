"""Download DR4 epoch astrometry for comparison stars near the control (one polite request at a time).
Usage: python -I scripts/gaia_ml/lead/fetch_comparison.py N

The candidate list (results/gaia_ml/control/comparison_candidates.csv) came from this query on the ESA Gaia
archive, with the control itself removed and the rows sorted by separation; the nearest N are downloaded:
  SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.parallax, g.pmra, g.pmdec,
         g.astrometric_excess_noise,
         DISTANCE(POINT('ICRS',g.ra,g.dec),POINT('ICRS',189.38562734,-66.11136867)) AS sep
  FROM gaiadr4.gaia_source AS g
  WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',189.38562734,-66.11136867,0.12))
    AND g.phot_g_mean_mag BETWEEN 14.2 AND 15.4 AND g.ruwe < 1.2 AND g.bp_rp BETWEEN 1.6 AND 3.2
"""
import os, sys, time, requests, pandas as pd
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
c = pd.read_csv("results/gaia_ml/control/comparison_candidates.csv").sort_values("sep").head(N)
H = {"User-Agent": "astro-research-client"}
for sid in c.source_id:
    d = "data/gaia_ml/control_comp/%d" % sid; os.makedirs(d, exist_ok=True); f = os.path.join(d, "epoch_astrometry.dat")
    if os.path.exists(f) and os.path.getsize(f) > 10000:
        continue
    url = "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+%d&FORMAT=csv&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD" % sid
    for attempt in range(3):
        try:
            r = requests.get(url, headers=H, timeout=180)
            if r.status_code == 200 and r.text.startswith("solution_id"):
                open(f, "w", encoding="utf-8").write(r.text); print(sid, "ok", len(r.text), flush=True); break
            print(sid, "status", r.status_code, len(r.content), flush=True)
        except Exception as e:
            print(sid, "err", repr(e)[:100], flush=True)
        time.sleep(20)
    time.sleep(3)
print("done", sum(os.path.exists("data/gaia_ml/control_comp/%d/epoch_astrometry.dat" % s) for s in c.source_id), "of", len(c))

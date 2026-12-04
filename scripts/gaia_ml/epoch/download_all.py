"""Sequential polite download of DR4 EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY for the six events.
Skips files already present. Run from the project folder: python -I scripts/gaia_ml/epoch/download_all.py"""
import os, sys, time
sys.path.insert(0, os.path.dirname(__file__))
from fetch import fetch
IDS = [5860179620698137600, 4511290951726598656, 4258874624245218304,
       4050046339277832832, 4043504794840743040, 4040806872563108736]
BASE = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE={rt}&ID=Gaia+DR4+{sid}"
        "&FORMAT=csv&RELEASE=Gaia+DR4&DATA_STRUCTURE={ds}")
# EPOCH_PHOTOMETRY with DATAMODEL_STANDARD returned HTTP 500 (server-side IllegalStateException)
# for csv and votable_plain on 2026-12-03; DATAMODEL_GAIA works.
PRODUCTS = [("EPOCH_ASTROMETRY", "epoch_astrometry.dat", "DATAMODEL_STANDARD"),
            ("EPOCH_PHOTOMETRY", "epoch_photometry_gaiadm.csv", "DATAMODEL_GAIA")]
for sid in IDS:
    for rt, name, ds in PRODUCTS:
        out = f"data/gaia_ml/epoch/raw/{sid}/{name}"
        if os.path.exists(out) and os.path.getsize(out) > 1000:
            continue
        res = fetch(BASE.format(rt=rt, sid=sid, ds=ds), out)
        print(sid, rt, res, flush=True)
        if res[0] != 200:
            print("non-200: aborting so no further requests are spent", flush=True)
            sys.exit(1)
        time.sleep(3)

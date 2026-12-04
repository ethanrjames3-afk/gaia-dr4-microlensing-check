"""Download the three small Gaia DR4 tables the catalogue pass needs, one polite query at a time.
Usage (from the repository root): python -I scripts/gaia_ml/fetch_catalogue.py
Writes data/gaia_ml/raw/vari_microlensing_dr4.csv, ml_alert_names.csv, ml_gaia_source.csv.
Gaia data are distributed by ESA under CC BY-NC 3.0 IGO; see LICENSES.md."""
import os, time, requests
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
H = {"User-Agent": "astro-research-client"}
Q = {
 "vari_microlensing_dr4.csv": "SELECT * FROM gaiadr4.vari_microlensing",
 "ml_alert_names.csv": "SELECT DISTINCT a.source_id, a.name FROM gaiadr4.science_alerts AS a JOIN gaiadr4.vari_microlensing AS m ON a.source_id=m.source_id",
 "ml_gaia_source.csv": "SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp, g.ruwe FROM gaiadr4.gaia_source AS g JOIN gaiadr4.vari_microlensing AS m ON g.source_id=m.source_id",
}
os.makedirs("data/gaia_ml/raw", exist_ok=True)
for name, adql in Q.items():
    r = requests.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, headers=H, timeout=120)
    r.raise_for_status()
    open(os.path.join("data/gaia_ml/raw", name), "w", encoding="utf-8").write(r.text)
    print(name, r.text.count("\n") - 1, "rows")
    time.sleep(2)

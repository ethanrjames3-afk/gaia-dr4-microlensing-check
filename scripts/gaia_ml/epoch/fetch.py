"""Polite fetcher for Gaia DR4 DataLink products.
One request at a time, >=2 s gap, UA 'astro-research-client', retries on 429/5xx.
Usage: python -I scripts/gaia_ml/epoch/fetch.py <url> <outfile>
Keeps a request log in data/gaia_ml/epoch/raw/requests.log
"""
import sys, time, os, requests, datetime
UA = {"User-Agent": "astro-research-client"}
LOG = "data/gaia_ml/epoch/raw/requests.log"
TIMEOUT = 400
STAMP = "data/gaia_ml/epoch/raw/.last_request"

def fetch(url, out, tries=1):
    for k in range(tries):
        if os.path.exists(STAMP):
            dt = time.time() - os.path.getmtime(STAMP)
            if dt < 2.5: time.sleep(2.5 - dt)
        try:
            r = requests.get(url, headers=UA, timeout=(30, TIMEOUT))
        except requests.exceptions.RequestException as e:
            open(STAMP, "w").write(url)
            with open(LOG, "a") as f:
                f.write(f"{datetime.datetime.utcnow().isoformat()} EXC {type(e).__name__} {url}\n")
            time.sleep(30 * (k + 1)); continue
        open(STAMP, "w").write(url)
        with open(LOG, "a") as f:
            f.write(f"{datetime.datetime.utcnow().isoformat()} {r.status_code} {len(r.content)} {url}\n")
        if r.status_code == 429 or r.status_code >= 500:
            os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
            open(out + f".err{r.status_code}.txt", "wb").write(r.content)
            time.sleep(20 * (k + 1)); continue
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        open(out, "wb").write(r.content)
        return r.status_code, r.headers.get("content-type"), len(r.content)
    return None, None, 0

if __name__ == "__main__":
    print(fetch(sys.argv[1], sys.argv[2]))

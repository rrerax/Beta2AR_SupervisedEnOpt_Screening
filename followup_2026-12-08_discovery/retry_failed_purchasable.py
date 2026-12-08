"""Retry the PubChem lookups that failed, then report the final tally.

The first sweep resolved 2,925 of 3,643 candidates and left 547 unresolved: 516
exhausted their three attempts under 12-way concurrency, and 31 came back HTTP 400,
which usually means the SMILES did not survive URL encoding intact.

A lookup that failed is not evidence of anything, so it must not be counted as
"no vendor". This script drops those entries from the cache and refetches them at
low concurrency with the SMILES passed as a POST body instead of a URL path
segment, which removes the encoding failure entirely.

Usage:
    python retry_failed_purchasable.py
"""

import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "purchasable_library.cache.json"
CANDIDATES = HERE / "candidates_library.csv"
OUT = HERE / "purchasable_library.csv"
BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view"
UA = {"User-Agent": "beta2ar-screen/1.0 (academic use)"}
FAILED = {"exhausted", "http_400", "http_502", "http_429", "http_503", "no_cid"}


def get_json(url, data=None, tries=4):
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as fh:
                return json.loads(fh.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {"__status__": "not_found"}
            if exc.code == 400:
                return {"__status__": "http_400"}
            if attempt == tries - 1:
                return {"__status__": f"http_{exc.code}"}
            import time
            time.sleep(2.0 * (attempt + 1))
        except Exception:
            if attempt == tries - 1:
                return {"__status__": "exhausted"}
            import time
            time.sleep(2.0 * (attempt + 1))
    return {"__status__": "exhausted"}


def lookup(smiles):
    # POST keeps the SMILES out of the URL, which is what broke the 400s.
    body = urllib.parse.urlencode({"smiles": smiles}).encode()
    cid_json = get_json(f"{BASE}/compound/smiles/cids/JSON", data=body)
    status = cid_json.get("__status__")
    if status:
        return {"status": status, "cid": None, "n_flag": 0, "source": "post"}
    cids = cid_json.get("IdentifierList", {}).get("CID") or []
    if not cids:
        return {"status": "no_cid", "cid": None, "n_flag": 0, "source": "post"}
    cid = cids[0]
    view = get_json(f"{VIEW}/data/compound/{cid}/JSON?heading=Chemical+Vendors")
    vs = view.get("__status__")
    if vs == "not_found":
        return {"status": "no_vendors", "cid": cid, "n_flag": 0, "source": "post"}
    if vs:
        return {"status": vs, "cid": cid, "n_flag": 0, "source": "post"}
    flags = []

    def walk(node):
        if isinstance(node, dict):
            info = node.get("Information")
            if isinstance(info, list):
                for item in info:
                    b = item.get("Value", {}).get("Boolean")
                    if isinstance(b, list) and b:
                        flags.append(bool(b[0]))
            for child in node.get("Section", []) or []:
                walk(child)
        elif isinstance(node, list):
            for child in node:
                walk(child)

    walk(view)
    if flags and all(flags):
        return {"status": "vendors", "cid": cid, "n_flag": len(flags), "source": "post"}
    return {"status": "heading_no_vendor", "cid": cid, "n_flag": len(flags), "source": "post"}


def main():
    cache = json.loads(CACHE.read_text())
    cand = pd.read_csv(CANDIDATES)
    smiles = dict(zip(cand["ligand_id"], cand["smiles"]))

    todo = [lid for lid, v in cache.items() if v.get("status") in FAILED]
    print(f"retrying {len(todo)} of {len(cache)} cached entries")

    for i, lid in enumerate(todo, 1):
        cache[lid] = lookup(smiles[lid])
        if i % 25 == 0:
            CACHE.write_text(json.dumps(cache))
            print(f"  {i}/{len(todo)}", flush=True)
    CACHE.write_text(json.dumps(cache))

    rows = []
    for lid in cand["ligand_id"]:
        v = cache.get(lid)
        if v is None:
            continue
        rows.append({"ligand_id": lid, **v})
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)

    print("\nstatus counts:")
    print(out["status"].value_counts().to_string())
    print(f"\npurchasable: {int((out['status'] == 'vendors').sum())} / {len(out)}")
    still = out["status"].isin(FAILED).sum()
    print(f"still unresolved: {int(still)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

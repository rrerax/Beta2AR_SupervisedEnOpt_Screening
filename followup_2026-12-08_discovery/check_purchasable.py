"""Is anything in this library actually buyable?

The leaderboard cannot be turned into a purchase list because ChEMBL37 chemreps
are literature compounds, and nothing in the repository records whether any of
them can be ordered. This script answers that question against PubChem, which
publishes a "Chemical Vendors" section for every compound at least one supplier
lists.

A positive result here is the difference between a screening result and a
discovery result: a molecule nobody sells cannot be assayed by this project, and
a molecule nobody has assayed against beta-2 is the only kind worth buying.

Method, and its check: the vendor section carries a single boolean, true when at
least one supplier lists the compound. Verified on aspirin (CID 2244) and
propranolol (CID 4946), both true, and on a compound with no supplier entry,
which returns 404 for that heading.

Usage:
    python check_purchasable.py --input <csv with ligand_id,smiles> --out <csv> [--workers 8]
"""

import argparse
import json
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view"
UA = {"User-Agent": "beta2ar-screen/1.0 (academic use)"}
LOCK = threading.Lock()
LAST = [0.0]
MIN_INTERVAL = 0.21  # 5 requests per second is PubChem's published ceiling


def _throttle():
    with LOCK:
        now = time.monotonic()
        wait = MIN_INTERVAL - (now - LAST[0])
        if wait > 0:
            time.sleep(wait)
        LAST[0] = time.monotonic()


def _get(url, tries=3):
    for attempt in range(tries):
        _throttle()
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=25) as fh:
                return json.loads(fh.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {"__status__": "not_found"}
            if exc.code in (429, 503):
                time.sleep(2.0 * (attempt + 1))
                continue
            return {"__status__": f"http_{exc.code}"}
        except Exception as exc:  # noqa: BLE001 - network flakiness is expected
            if attempt == tries - 1:
                return {"__status__": f"error:{type(exc).__name__}"}
            time.sleep(1.2 * (attempt + 1))
    return {"__status__": "exhausted"}


def vendors_for_smiles(smiles):
    """Return (status, cid, flag_count, source)."""
    enc = urllib.parse.quote(smiles, safe="")
    cid_json = _get(f"{BASE}/compound/smiles/{enc}/cids/JSON")
    if cid_json.get("__status__"):
        return (cid_json["__status__"], None, 0, "")
    cids = cid_json.get("IdentifierList", {}).get("CID") or []
    if not cids:
        return ("no_cid", None, 0, "")
    cid = cids[0]

    view = _get(f"{VIEW}/data/compound/{cid}/JSON?heading=Chemical+Vendors")
    if view.get("__status__") == "not_found":
        return ("no_vendors", cid, 0, "")
    if view.get("__status__"):
        return (view["__status__"], cid, 0, "")

    # The section publishes one boolean: true when at least one supplier lists
    # the compound. There are no per-vendor names under this heading.
    flag = []

    def walk(node):
        if isinstance(node, dict):
            info = node.get("Information")
            if isinstance(info, list):
                for item in info:
                    b = item.get("Value", {}).get("Boolean")
                    if isinstance(b, list) and b:
                        flag.append(bool(b[0]))
            for child in node.get("Section", []) or []:
                walk(child)
        elif isinstance(node, list):
            for child in node:
                walk(child)

    walk(view)
    if flag and all(flag):
        return ("vendors", cid, len(flag), "pubchem_boolean")
    return ("heading_no_vendor", cid, len(flag), "pubchem_boolean")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    df = pd.read_csv(args.input)
    if args.limit:
        df = df.head(args.limit)

    cache_path = Path(args.out).with_suffix(".cache.json")
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    todo = [(r.ligand_id, r.smiles) for r in df.itertuples(index=False) if r.ligand_id not in cache]
    print(f"{len(df)} rows, {len(cache)} already cached, {len(todo)} to fetch", flush=True)

    done = [0]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(vendors_for_smiles, smi): lid for lid, smi in todo}
        for fut in as_completed(futures):
            lid = futures[fut]
            status, cid, nflag, src = fut.result()
            cache[lid] = {"status": status, "cid": cid, "n_flag": nflag, "source": src}
            done[0] += 1
            if done[0] % 50 == 0:
                cache_path.write_text(json.dumps(cache))
                hits = sum(1 for v in cache.values() if v["status"] == "vendors")
                print(f"  {done[0]}/{len(todo)}  purchasable so far: {hits}", flush=True)
    cache_path.write_text(json.dumps(cache))

    out = pd.DataFrame([{"ligand_id": lid, **v} for lid, v in cache.items() if lid in set(df["ligand_id"])])
    out = df[["ligand_id"]].merge(out, on="ligand_id", how="left")
    out.to_csv(args.out, index=False)

    counts = out["status"].value_counts(dropna=False)
    print("\nstatus counts:")
    print(counts.to_string())
    print(f"\npurchasable: {int(counts.get('vendors', 0))} / {len(out)}")


if __name__ == "__main__":
    sys.exit(main())

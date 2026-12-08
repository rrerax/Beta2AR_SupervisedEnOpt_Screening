#!/usr/bin/env python3
"""Extract contact features incrementally while docking runs.

Why this exists
---------------
The pose directory vanished from disk once mid-session, and nothing in the code
deletes it. Poses are the only irreplaceable output of Stage A, so a single lost
directory would discard hours of docking.

This watcher decouples the two: it scans the pose directory on an interval and
appends features for any pose it has not seen, to `pilot_features_live.csv`. If
poses disappear afterwards, the features are already on disk. If a pose is ever
missing at the end, the final `extract_pilot_features.py` pass will regenerate it
after re-docking only that ligand.

Design notes
------------
- Receptors are parsed once per conformation and kept in memory, since parsing a
  4,259-atom PDBQT four times a minute is wasted work.
- The output is appended, not rewritten, so a crash loses at most one interval.
- Seen ligands are tracked in memory and by re-reading the CSV header, so
  restarting the watcher does not duplicate rows.
- It never deletes or moves a pose.
"""

from __future__ import annotations

import argparse
import importlib.util
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RECEPTORS = REPO / "data/processed/receptors"
POSES = HERE / "work/poses"
OUT = HERE / "pilot_features_live.csv"


def load_extractor():
    spec = importlib.util.spec_from_file_location("cf", HERE / "contact_features.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--interval", type=int, default=120)
    ap.add_argument("--max-minutes", type=int, default=360)
    args = ap.parse_args()

    cf = load_extractor()

    seen: set[tuple[str, str]] = set()
    if OUT.exists():
        prev = pd.read_csv(OUT, usecols=["ligand_id", "conformation_id"])
        seen = set(zip(prev.ligand_id.astype(str), prev.conformation_id.astype(str)))
        print(f"resuming with {len(seen)} rows already present")

    receptors: dict[str, tuple] = {}
    started = time.time()
    total_added = 0

    while (time.time() - started) / 60 < args.max_minutes:
        added = 0
        for conf_dir in sorted(p for p in POSES.iterdir() if p.is_dir() and not p.name.startswith("_")):
            conf = conf_dir.name
            if conf not in receptors:
                rec_path = RECEPTORS / f"{conf}.pdbqt"
                if not rec_path.exists():
                    continue
                receptor = cf.parse_pdbqt(rec_path)
                pocket, offset = cf.resolve_pocket(receptor)
                receptors[conf] = (receptor, pocket, offset)
                print(f"loaded receptor {conf} (offset {offset:+d})")
            receptor = receptors[conf][0]

            for f in sorted(conf_dir.glob("*.pdbqt")):
                key = (f.stem, conf)
                if key in seen:
                    continue
                try:
                    row = cf.features(cf.parse_pdbqt(f, first_model=True), receptor)
                except Exception as exc:
                    print(f"  skip {conf}/{f.name}: {exc}")
                    continue
                row["ligand_id"] = f.stem
                row["conformation_id"] = conf
                header = not OUT.exists()
                pd.DataFrame([row]).to_csv(OUT, mode="a", header=header, index=False)
                seen.add(key)
                added += 1

        if added:
            total_added += added
            print(f"+{added} rows ({total_added} this session, {len(seen)} total)", flush=True)
        time.sleep(args.interval)

    print(f"watcher stopping after {args.max_minutes} min; {len(seen)} rows on disk")


if __name__ == "__main__":
    main()

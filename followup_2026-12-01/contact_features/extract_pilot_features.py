#!/usr/bin/env python3
"""Extract contact features for the pilot poses, one receptor per conformation.

This is a thin wrapper around contact_features.py that keeps the receptor/pose
pairing correct. Each conformation's poses are in that conformation's own
coordinate frame, so pairing them with the wrong receptor silently returns zero
contacts for the whole block.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RECEPTORS = REPO / "data/processed/receptors"
POSES = HERE / "work/poses"


def load_extractor():
    spec = importlib.util.spec_from_file_location("cf", HERE / "contact_features.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    cf = load_extractor()
    rows = []
    for conf_dir in sorted(p for p in POSES.iterdir() if p.is_dir()):
        conf = conf_dir.name
        receptor_path = RECEPTORS / f"{conf}.pdbqt"
        if not receptor_path.exists():
            print(f"skip {conf}: no receptor")
            continue
        receptor = cf.parse_pdbqt(receptor_path)
        pocket, offset = cf.resolve_pocket(receptor)

        files = sorted(conf_dir.glob("*.pdbqt"))
        ok = 0
        for f in files:
            try:
                row = cf.features(cf.parse_pdbqt(f, first_model=True), receptor)
            except Exception as exc:
                print(f"  skip {f.name}: {exc}")
                continue
            row["ligand_id"] = f.stem
            row["conformation_id"] = conf
            rows.append(row)
            ok += 1
        zero = sum(1 for r in rows if r["conformation_id"] == conf and r["total_contacts"] == 0)
        print(f"{conf:<26} {ok:>4} poses, offset {offset:+d}, "
              f"{zero} with zero contacts")

    df = pd.DataFrame(rows)
    df.to_csv(HERE / "pilot_features.csv", index=False)
    print(f"\nwrote pilot_features.csv  shape {df.shape}")


if __name__ == "__main__":
    main()

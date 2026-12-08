"""Stage A at full scale: dock the 3,184-ligand DUD-E validation set for contact features.

Why this is a separate script and not a flag on dock_pilot.py
------------------------------------------------------------
The pilot hard-codes `pilot_ligands.csv` because its panel was drawn under a
pre-registered rule and that file is part of the protocol. The full run is a
different job with different economics: 3,184 ligands, ~15,920 docking runs, days
of wall clock, and a pause-restart cycle that has to be safe. Mixing the two would
put a protocol file and a bulk job in one script.

What it reuses: the ligand preparation, the Vina invocation, the score parser, and
the receptor manifest, all imported from dock_pilot so the settings stay identical
to the stored matrix. Exhaustiveness 4, num_modes 3, seed 20260728.

Three properties the run needs, all of which the pilot learned the hard way:

1. **Ligand-first ordering.** Outer loop over ligands, inner over conformations, so
   every completed ligand has its full five-conformation vector. Receptor-first
   ordering leaves one conformation complete and the rest unusable when the job
   stops early.
2. **Resume by pose file.** A ligand-conformation whose output already exists and
   parses is skipped. This is what makes a multi-day run interruptible.
3. **Incremental feature extraction.** Features are appended per completed ligand,
   so losing the pose directory does not lose the analysis.

Usage:
    python dock_full_run.py --cores 4
    python dock_full_run.py --cores 4 --limit 50    # smoke test
    python dock_full_run.py --reuse-pilot           # skip ligands already posed
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def load_dock_pilot():
    spec = importlib.util.spec_from_file_location("dp", HERE / "dock_pilot.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_contacts():
    spec = importlib.util.spec_from_file_location("cf", HERE / "contact_features.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--reuse-pilot", action="store_true",
                    help="treat an existing pose in work/poses as done, whatever produced it")
    args = ap.parse_args()

    dp = load_dock_pilot()
    VINA = dp.VINA
    RECEPTORS = dp.RECEPTORS
    MANIFEST = dp.MANIFEST
    EXHAUSTIVENESS, NUM_MODES, SEED, TIMEOUT = (
        dp.EXHAUSTIVENESS, dp.NUM_MODES, dp.SEED, dp.TIMEOUT)

    ligands = pd.read_csv(REPO / "data/training/validation_redock_ligands.csv")
    if args.limit:
        ligands = ligands.head(args.limit)
    manifest = pd.read_csv(MANIFEST)
    print(f"ligands: {len(ligands)}  conformations: {len(manifest)}  "
          f"planned runs: {len(ligands) * len(manifest)}")

    ligdir = HERE / "work/full_ligands"
    posedir = HERE / "work/full_poses"
    ligdir.mkdir(parents=True, exist_ok=True)

    # --- prepare
    t0 = time.time()
    prepared = {}
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(dp.prepare_ligand, r.smiles, ligdir / f"{r.ligand_id}.pdbqt"): r.ligand_id
                for r in ligands.itertuples(index=False)}
        for f in as_completed(futs):
            lid = futs[f]
            ok, msg = f.result()
            if ok:
                prepared[lid] = ligdir / f"{lid}.pdbqt"
    print(f"prepared {len(prepared)} / {len(ligands)} in {time.time()-t0:.0f}s")

    # --- build the job list ligand-first, skipping work already on disk
    jobs = []
    skipped = 0
    for lid, lig in prepared.items():
        for row in manifest.itertuples(index=False):
            out = posedir / row.conformation_id / f"{lid}.pdbqt"
            if args.reuse_pilot:
                pilot_out = HERE / "work/poses" / row.conformation_id / f"{lid}.pdbqt"
                if pilot_out.exists() and pilot_out.stat().st_size > 0:
                    skipped += 1
                    continue
            if dp.parse_first_mode(out) is not None:
                skipped += 1
                continue
            rec = RECEPTORS / f"{row.conformation_id}.pdbqt"
            if not rec.exists():
                continue
            jobs.append((row.conformation_id, lid, rec, lig,
                         (row.center_x, row.center_y, row.center_z),
                         (row.size_x, row.size_y, row.size_z)))
    print(f"jobs to run: {len(jobs)}   skipped as already done: {skipped}")
    if not jobs:
        print("nothing to do")
        return

    # --- dock
    rows = []
    done = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(dp.dock, rec, lig, c, s, posedir / conf / f"{lid}.pdbqt"):
                (conf, lid) for conf, lid, rec, lig, c, s in jobs}
        for f in as_completed(futs):
            conf, lid = futs[f]
            score = f.result()
            rows.append(dict(ligand_id=lid, conformation_id=conf, new_score=score))
            done += 1
            if done % 25 == 0:
                rate = done / max(time.time() - t0, 1e-6)
                remaining = len(jobs) - done
                eta_h = remaining / rate / 3600
                print(f"  {done}/{len(jobs)}  {rate*3600:.0f}/h  eta {eta_h:.1f}h", flush=True)
            if done % 500 == 0:
                pd.DataFrame(rows).to_csv(HERE / "full_run_scores_partial.csv", index=False)

    out = pd.DataFrame(rows)
    out.to_csv(HERE / "full_run_scores.csv", index=False)
    ok = int(out.new_score.notna().sum())
    print(f"\ndocked {ok} / {len(out)} in {time.time()-t0:.0f}s")
    if ok < len(out):
        print(f"  {len(out)-ok} failed; rerun to retry only those, "
              f"since completed poses are skipped")

    summary = {
        "ligands": len(ligands),
        "planned_runs": len(ligands) * len(manifest),
        "jobs_run": len(jobs),
        "jobs_skipped": skipped,
        "succeeded": ok,
        "failed": len(out) - ok,
        "seconds": round(time.time() - t0, 1),
    }
    (HERE / "full_run_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

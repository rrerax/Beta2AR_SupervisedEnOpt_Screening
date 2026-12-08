#!/usr/bin/env python3
"""Stage A: prepare and dock the pilot panel (100 actives + 100 negatives x 5).

Settings are copied from configs/beta2ar_screen.yml so that the new runs are
comparable with the stored 149,325-row matrix: exhaustiveness 4, num_modes 3,
seed 20260728, and the box centres recorded in results/tables/receptor_manifest.csv.

Two safeguards:

1. Every new score is compared against the stored matrix for the same ligand and
   conformation. Identical settings and seed should reproduce the stored value to
   within rounding; a large disagreement means the ligand preparation differs from
   the original run and the pilot must not proceed.

2. Poses are written per ligand per conformation, so the feature extractor can
   find them. Only mode 1 is kept, matching what the stored matrix recorded.
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
VINA = REPO / "tools/vina.exe"
RECEPTORS = REPO / "data/processed/receptors"
MANIFEST = REPO / "results/tables/receptor_manifest.csv"

EXHAUSTIVENESS = 4
NUM_MODES = 3
SEED = 20260728
TIMEOUT = 600


def prepare_ligand(smiles: str, out: Path) -> tuple[bool, str]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False, "parse_failed"
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        if AllChem.EmbedMolecule(mol, randomSeed=SEED, useRandomCoords=True) != 0:
            return False, "embed_failed"
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=300)

    preparator = MoleculePreparation()
    setups = preparator.prepare(mol)
    if not setups:
        return False, "meeko_no_setup"
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        return False, f"meeko_write:{err[:60]}"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(pdbqt, encoding="utf-8")
    return True, "ok"


SCORE_RE = re.compile(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)")


def parse_first_mode(path: Path) -> float | None:
    if not path.exists():
        return None
    hit = SCORE_RE.search(path.read_text(errors="ignore"))
    return float(hit.group(1)) if hit else None


def dock(receptor_pdbqt: Path, ligand_pdbqt: Path, center, size, out_pdbqt: Path) -> float | None:
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    # resume support: a pose that already exists is scored from the file rather
    # than re-docked, so a pause never costs work twice
    existing = parse_first_mode(out_pdbqt)
    if existing is not None:
        return existing
    cmd = [
        str(VINA),
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.3f}",
        "--size_y", f"{size[1]:.3f}",
        "--size_z", f"{size[2]:.3f}",
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--seed", str(SEED),
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    try:
        subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return None
    return parse_first_mode(out_pdbqt)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cores", type=int, default=10)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--panel", default="pilot_ligands.csv",
                    help="which panel csv to dock; use pilot_ligands_v2.csv for the "
                         "logP-matched panel")
    ap.add_argument("--scores-out", default="pilot_scores.csv")
    args = ap.parse_args()

    panel = pd.read_csv(HERE / args.panel)
    if args.limit:
        panel = panel.head(args.limit)
    print(f"panel: {len(panel)} ligands "
          f"({(panel.ligand_class == 'active').sum()} active, "
          f"{(panel.ligand_class != 'active').sum()} negative)")

    manifest = pd.read_csv(MANIFEST)
    ligdir = HERE / "work/ligands"
    posedir = HERE / "work/poses"

    # 1. prepare
    print("preparing ligands ...")
    prepared = {}
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(prepare_ligand, r.smiles, ligdir / f"{r.ligand_id}.pdbqt"): r.ligand_id
                for r in panel.itertuples(index=False)}
        for f in as_completed(futs):
            lid = futs[f]
            ok, msg = f.result()
            if ok:
                prepared[lid] = ligdir / f"{lid}.pdbqt"
    print(f"  prepared {len(prepared)} / {len(panel)}")

    # 2. dock
    # Job order is ligand-major, conformation-minor. The previous order was
    # conformation-major, which meant a stop at any point left one receptor with
    # a full panel and the others with a handful, so nothing could be compared
    # until the very end. Ligand-major means every completed ligand has all five
    # scores, and the panel stays analysable if the run is interrupted.
    jobs = []
    receptor_info = {}
    for row in manifest.itertuples(index=False):
        rec = RECEPTORS / f"{row.conformation_id}.pdbqt"
        if not rec.exists():
            print(f"  missing receptor {rec.name}")
            continue
        receptor_info[row.conformation_id] = (
            rec,
            (row.center_x, row.center_y, row.center_z),
            (row.size_x, row.size_y, row.size_z),
        )

    for lid, lig in prepared.items():
        for conf, (rec, center, size) in receptor_info.items():
            jobs.append((conf, lid, rec, lig, center, size))

    print(f"docking {len(jobs)} jobs on {args.cores} threads ...")
    t0 = time.time()
    rows = []
    done = 0
    with ThreadPoolExecutor(max_workers=args.cores) as ex:
        futs = {ex.submit(dock, rec, lig, c, s, posedir / conf / f"{lid}.pdbqt"):
                (conf, lid) for conf, lid, rec, lig, c, s in jobs}
        for f in as_completed(futs):
            conf, lid = futs[f]
            score = f.result()
            rows.append(dict(ligand_id=lid, conformation_id=conf, new_score=score))
            done += 1
            if done % 100 == 0:
                print(f"  {done}/{len(jobs)}  {time.time()-t0:.0f}s")

    new = pd.DataFrame(rows)
    new.to_csv(HERE / args.scores_out, index=False)
    got = new.new_score.notna().sum()
    print(f"\ndocked {got} / {len(new)} successfully in {time.time()-t0:.0f}s")

    # 3. reproduce the stored matrix
    stored = pd.read_csv(REPO / "results/tables/docking_scores.csv",
                         usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    stored["ligand_id"] = stored["ligand_id"].astype(str)
    dec = pd.read_csv(REPO / "results/tables/docking_scores_decoy_set.csv",
                      usecols=["ligand_id", "conformation_id", "best_score_kcal_mol"])
    dec["ligand_id"] = dec["ligand_id"].astype(str)
    stored = pd.concat([stored, dec])
    merged = new.merge(stored, on=["ligand_id", "conformation_id"], how="inner").dropna()
    if len(merged):
        d = (merged.new_score - merged.best_score_kcal_mol)
        print(f"reproduction check on {len(merged)} overlapping runs:")
        print(f"  median |difference| {d.abs().median():.3f} kcal/mol")
        print(f"  fraction within 0.1     {(d.abs() <= 0.1).mean():.3f}")
        print(f"  mean signed difference  {d.mean():+.3f}")
    else:
        print("no overlap with the stored matrix to check against")


if __name__ == "__main__":
    main()

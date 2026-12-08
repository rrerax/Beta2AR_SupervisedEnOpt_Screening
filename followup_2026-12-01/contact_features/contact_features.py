#!/usr/bin/env python3
"""Contact fingerprints for a docked pose against the beta-2 orthosteric site.

What this computes
------------------
For each of thirteen named pocket residues, three numbers:

    1. number of ligand-receptor heavy-atom pairs within 4.0 A
    2. minimum heavy-atom distance, A
    3. whether any polar candidate pair exists (N/O/S on both sides, <= 3.5 A)

plus five global numbers:

    4. total heavy-atom pairs within 4.0 A
    5. number of distinct residues contacted within 4.0 A
    6. hydrophobic fraction of the contacts
    7. total polar-candidate pairs
    8. buried-atom proxy: contacted ligand heavy atoms / total ligand heavy atoms

That is 13 x 3 + 5 = 44 features.

A second block of thirteen features is also written, prefixed `hb_`. Those use
the actual hydrogen coordinates and the geometric rule the repository already
uses elsewhere: H...acceptor <= 2.5 A and donor-H...acceptor angle >= 120 deg.
They are reported separately because the 44-feature block is the pre-declared
set, and adding geometry-verified hydrogen bonds is a different hypothesis.

Residue numbering
-----------------
The receptor PDBQT files in this project carry residue numbers offset by 1000
(Asp113 is 1113, Ser203 is 1203). The parser tries both the plain number and the
+1000 number and reports which one it used, so the output is never silently
wrong about which residue it measured.

Usage
-----
    python contact_features.py --pose P.pdbqt --receptor R.pdbqt
    python contact_features.py --poses ROOT --receptor R.pdbqt --out feats.csv

The batch mode walks ROOT for *.pdbqt and uses the file stem as ligand id.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Pocket definition. Numbers are the crystal numbers; the parser resolves the
# offset used by a given receptor file.
# ---------------------------------------------------------------------------
POCKET = [
    ("ASP", 113),   # salt bridge to the ligand amine
    ("SER", 203),   # catechol / resorcinol hydroxyl
    ("SER", 204),
    ("SER", 207),
    ("ASN", 312),   # second shell polar
    ("PHE", 193),   # aromatic cage
    ("PHE", 290),
    ("VAL", 114),   # hydrophobic pocket
    ("ILE", 309),
    ("TRP", 109),
    ("TYR", 316),
    ("TYR", 308),
    ("PHE", 289),
]

POLAR_ELEMENTS = {"N", "O", "S", "OA", "NA", "SA", "NS", "OS"}
HYDROPHOBIC_ELEMENTS = {"C", "A", "F", "CL", "BR", "I"}

CONTACT_CUTOFF = 4.0
POLAR_CUTOFF = 3.5
HBOND_CUTOFF = 2.5
HBOND_ANGLE = 120.0


# ---------------------------------------------------------------------------
def parse_pdbqt(path: Path, first_model: bool = False) -> list[dict]:
    """Read ATOM/HETATM records. Keeps hydrogens; marks them explicitly."""
    atoms: list[dict] = []
    in_first = not first_model
    for line in path.read_text(errors="ignore").splitlines():
        if first_model:
            if line.startswith("MODEL"):
                in_first = line.split()[-1] == "1"
                continue
            if line.startswith("ENDMDL") and in_first:
                break
        if not in_first or not line.startswith(("ATOM", "HETATM")):
            continue
        # atom name column; element column exists in pdbqt but is unreliable for
        # hydrogens named HD / H1, so fall back to the name
        name = line[12:16].strip()
        adtype = line[77:79].strip().upper()
        if not adtype:
            adtype = name[0].upper()
        is_h = adtype in {"H", "HD", "HS", "HP", "HO"} or name.upper().startswith("H")
        atoms.append({
            "name": name,
            "resname": line[17:20].strip().upper(),
            "chain": line[21].strip(),
            "resnum": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])], dtype=float),
            "adtype": adtype,
            "is_h": is_h,
        })
    return atoms


def heavy(atoms: list[dict]) -> list[dict]:
    return [a for a in atoms if not a["is_h"]]


def is_polar(adtype: str) -> bool:
    return adtype in POLAR_ELEMENTS or adtype[:1] in {"N", "O", "S"}


def is_hydrophobic(adtype: str) -> bool:
    return adtype in HYDROPHOBIC_ELEMENTS or adtype[:1] == "C"


def resolve_pocket(receptor_atoms: list[dict]) -> tuple[list[tuple[str, int, int]], int]:
    """Find which residue numbering the receptor uses.

    Returns a list of (resname, crystal_number, resolved_number) so feature
    columns can always be named with the crystal number, and the offset used.
    """
    present = {(a["resname"], a["resnum"]) for a in receptor_atoms}
    for offset in (0, 1000, -1000):
        hits = sum(1 for rn, num in POCKET if (rn, num + offset) in present)
        if hits >= len(POCKET) // 2:
            return [(rn, num, num + offset) for rn, num in POCKET], offset
    best = max((0, 1000, -1000),
               key=lambda o: sum(1 for rn, num in POCKET if (rn, num + o) in present))
    return [(rn, num, num + best) for rn, num in POCKET], best


def angle_degrees(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """Angle at b, in degrees."""
    v1, v2 = a - b, c - b
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 == 0 or n2 == 0:
        return 0.0
    cosang = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return math.degrees(math.acos(cosang))


def pair_distances(lig: np.ndarray, rec: np.ndarray) -> np.ndarray:
    """Full distance matrix, shape (len(lig), len(rec))."""
    diff = lig[:, None, :] - rec[None, :, :]
    return np.sqrt(np.einsum("ijk,ijk->ij", diff, diff))


# ---------------------------------------------------------------------------
def features(pose: list[dict], receptor: list[dict]) -> dict:
    lig_all = heavy(pose)
    rec_all = heavy(receptor)
    if not lig_all or not rec_all:
        raise ValueError("empty ligand or receptor")

    lig_types = [a["adtype"] for a in lig_all]
    rec_types = [a["adtype"] for a in rec_all]
    lig_xyz = np.array([a["xyz"] for a in lig_all])
    rec_xyz = np.array([a["xyz"] for a in rec_all])

    pocket, offset = resolve_pocket(receptor)
    rec_keys = np.array([f"{a['resname']}{a['resnum']}" for a in receptor if not a["is_h"]])
    # feature columns always use the crystal number, so the five receptor files
    # produce identically named columns despite different numbering offsets
    pocket_keys = [f"{rn}{crystal}" for rn, crystal, _ in pocket]
    pocket_resolved = [f"{rn}{resolved}" for rn, _, resolved in pocket]

    # global contact matrix
    dist = pair_distances(lig_xyz, rec_xyz)
    under = dist <= CONTACT_CUTOFF

    out: dict[str, float] = {"residue_offset": offset}

    lig_polar = np.array([is_polar(t) for t in lig_types])
    rec_polar = np.array([is_polar(t) for t in rec_types])
    lig_hydro = np.array([is_hydrophobic(t) for t in lig_types])
    rec_hydro = np.array([is_hydrophobic(t) for t in rec_types])

    polar_pair = (dist <= POLAR_CUTOFF) & lig_polar[:, None] & rec_polar[None, :]
    hydro_pair = under & lig_hydro[:, None] & rec_hydro[None, :]

    out["total_contacts"] = float(under.sum())
    out["distinct_residues"] = float(len(set(rec_keys[under.any(axis=0)])))
    out["hydrophobic_fraction"] = (
        float(hydro_pair.sum()) / float(under.sum()) if under.sum() else 0.0
    )
    out["polar_pairs"] = float(polar_pair.sum())
    contacted = np.where(under.any(axis=1))[0]
    out["buried_fraction"] = float(len(contacted)) / float(len(lig_all))

    # per residue
    for key, resolved_key in zip(pocket_keys, pocket_resolved):
        cols = np.where(rec_keys == resolved_key)[0]
        if cols.size == 0:
            out[f"n_{key}"] = 0.0
            out[f"d_{key}"] = 99.9
            out[f"p_{key}"] = 0.0
            continue
        sub = dist[:, cols]
        out[f"n_{key}"] = float((sub <= CONTACT_CUTOFF).sum())
        out[f"d_{key}"] = float(sub.min())
        out[f"p_{key}"] = float(polar_pair[:, cols].any())

    # hydrogen-bond geometry block, reported separately.
    # Two directions are needed because Vina's PDBQT output merges nonpolar
    # hydrogens: a ligand pose usually keeps only the polar amine hydrogen,
    # while the receptor keeps its O-H and N-H. So a phenolic ligand donor
    # cannot be checked geometrically at all, which is why the 44-feature block
    # above uses a distance-only polar proxy for those contacts.
    lig_h = [(i, a) for i, a in enumerate(pose) if a["is_h"]]
    rec_h = [(i, a) for i, a in enumerate(receptor) if a["is_h"]]
    parent_index = {}
    for hi, h in lig_h:
        d = [np.linalg.norm(h["xyz"] - a["xyz"]) for a in lig_all]
        parent_index[hi] = int(np.argmin(d))

    for (rn, crystal, num), key in zip(pocket, pocket_keys):
        rec_atoms = [a for a in rec_all if a["resname"] == rn and a["resnum"] == num and is_polar(a["adtype"])]
        rec_polar_idx = [i for i, a in enumerate(rec_all)
                         if a["resname"] == rn and a["resnum"] == num and is_polar(a["adtype"])]
        lig_polar_idx = [i for i, a in enumerate(lig_all) if is_polar(lig_all[i]["adtype"])]
        found = 0.0

        # ligand donor -> receptor acceptor
        for hi, h in lig_h:
            donor = parent_index[hi]
            if not is_polar(lig_all[donor]["adtype"]):
                continue
            for ci in rec_polar_idx:
                dist_h = float(np.linalg.norm(h["xyz"] - rec_xyz[ci]))
                if dist_h > HBOND_CUTOFF:
                    continue
                if angle_degrees(lig_xyz[donor], h["xyz"], rec_xyz[ci]) >= HBOND_ANGLE:
                    found = 1.0
                    break

        # receptor donor -> ligand acceptor
        if not found:
            for hi, h in rec_h:
                if h["resname"] != rn or h["resnum"] != num:
                    continue
                d_parent = [np.linalg.norm(h["xyz"] - a["xyz"]) for a in rec_all
                            if a["resname"] == rn and a["resnum"] == num]
                # parent is the nearest heavy atom in this residue
                same_res_heavy = [a for a in rec_all
                                  if a["resname"] == rn and a["resnum"] == num and not a["is_h"]]
                if not same_res_heavy:
                    continue
                dmin = min(np.linalg.norm(h["xyz"] - a["xyz"]) for a in same_res_heavy)
                parent = min(same_res_heavy, key=lambda a: np.linalg.norm(h["xyz"] - a["xyz"]))
                if dmin > 1.25 or not is_polar(parent["adtype"]):
                    continue
                for li in lig_polar_idx:
                    if float(np.linalg.norm(h["xyz"] - lig_xyz[li])) > HBOND_CUTOFF:
                        continue
                    if angle_degrees(parent["xyz"], h["xyz"], lig_xyz[li]) >= HBOND_ANGLE:
                        found = 1.0
                        break
                if found:
                    break

        out[f"hb_{key}"] = found

    out["n_ligand_hydrogens"] = float(len(lig_h))
    return out


# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pose")
    ap.add_argument("--poses", type=Path)
    ap.add_argument("--receptor", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    receptor = parse_pdbqt(args.receptor)
    print(f"receptor: {args.receptor.name}, {len(heavy(receptor))} heavy atoms")
    pocket, offset = resolve_pocket(receptor)
    print(f"residue offset detected: {offset:+d}  "
          f"(e.g. ASP {pocket[0][1]}, SER {pocket[1][1]})")

    if args.pose:
        row = features(parse_pdbqt(Path(args.pose), first_model=True), receptor)
        row["ligand"] = Path(args.pose).stem
        for k, v in row.items():
            print(f"  {k:<22} {v}")
        return

    if not args.poses:
        raise SystemExit("give --pose or --poses")

    rows = []
    files = sorted(args.poses.rglob("*.pdbqt"))
    print(f"batch: {len(files)} pose files")
    for i, f in enumerate(files, 1):
        try:
            row = features(parse_pdbqt(f, first_model=True), receptor)
        except Exception as exc:
            print(f"  skip {f.name}: {exc}")
            continue
        row["ligand"] = f.stem
        row["conformation"] = f.parent.name
        rows.append(row)
        if i % 100 == 0:
            print(f"  {i}/{len(files)}")

    df = pd.DataFrame(rows)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"wrote {args.out}  shape {df.shape}")


if __name__ == "__main__":
    main()

"""Convert a Vina PDBQT pose into a sanitizable RDKit mol using the source SMILES.

Two failures this code exists to avoid
-------------------------------------
1. **Lost formal charge.** Every molecule in this panel is protonated at pH 7.4,
   so the basic amine is [NH2+] with four bonds and charge +1. A PDBQT file records
   coordinates and AutoDock atom types, not formal charges, so a naive SDF
   conversion writes a neutral four-bond N and RDKit refuses it:

       Explicit valence for atom # 4 N, 4, is greater than permitted

   PoseBusters then cannot sanitize and every intramolecular test returns NaN,
   which reads as "no tests ran" rather than "the charge was lost".

2. **Reordered atoms.** Vina does not preserve the input atom order. Measured on
   this panel, the first pose starts `N C N C C C ...` while the SMILES that
   produced it starts `C C N C C C ...`. Matching by index therefore fails on 49
   of 50 molecules. Matching has to be by graph topology.

The approach: build a molecule from the pose coordinates with proximity bonding,
then let RDKit transplant bond orders and formal charges from the SMILES template.
That is the standard fix for PDB-derived ligands, and it is why the template is
required rather than optional.
"""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def _element_from_name(name: str) -> str:
    """Element from a PDB atom name.

    The last column of a PDBQT ATOM record is the AutoDock type, not the element:
    aromatic carbon is written `A`, an acceptor nitrogen `NA`. Reading that column
    as the element turns every aromatic carbon into an unknown symbol, so the
    element comes from the atom name instead.
    """
    letters = "".join(ch for ch in name if ch.isalpha())
    if not letters:
        return "C"
    two = letters[:2].upper()
    if two in ("CL", "BR", "MG", "ZN", "FE"):
        return two.capitalize()
    return letters[0].upper()


def pdb_block(pdbqt: Path, first_model_only: bool = True, drop_hydrogens: bool = True) -> str:
    """Rebuild a PDB block from PDBQT ATOM records with the element column fixed.

    Vina writes several modes into one file; only the top-ranked mode is the pose
    under discussion. Hydrogens are dropped because this panel's poses carry only
    the polar ones while the SMILES template carries implicit hydrogens, and the
    bond-order transplant requires matching atom counts.
    """
    out = []
    started = False
    for line in pdbqt.read_text(errors="replace").splitlines():
        if line.startswith("MODEL"):
            if started and first_model_only:
                break
            started = True
            continue
        if line.startswith("ENDMDL") and first_model_only and started:
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16]
        element = _element_from_name(name)
        if drop_hydrogens and element == "H":
            continue
        # Columns 1-66 are PDB-compatible; 67-76 are charge and AutoDock type and
        # must not be read as a PDB element, so they are replaced.
        out.append(f"{line[:66]:<66}{1.00:6.2f}{0.00:6.2f}          {element:>2}")
    return "\n".join(out) + "\nEND\n"


def pose_mol(pdbqt: Path, smiles: str) -> Chem.Mol | None:
    """Build a sanitized mol: template chemistry, pose geometry."""
    template = Chem.MolFromSmiles(smiles)
    if template is None:
        return None

    block = pdb_block(pdbqt)
    raw = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False)
    if raw is None or raw.GetNumAtoms() == 0:
        return None

    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(template, raw)
    except Exception:  # noqa: BLE001 - a pose that does not match its own SMILES
        return None
    if fixed is None:
        return None

    try:
        Chem.SanitizeMol(fixed)
    except Exception:  # noqa: BLE001
        return None
    return fixed


if __name__ == "__main__":
    import sys

    m = pose_mol(Path(sys.argv[1]), sys.argv[2])
    print("None" if m is None else Chem.MolToSmiles(m))

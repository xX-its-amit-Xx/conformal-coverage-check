"""Turn a molecule written as text (SMILES) into numbers a model can use."""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

FOUR = ["logp", "mol_weight", "rotatable_bonds", "aromatic_proportion"]
_FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def mol(smiles: str) -> Chem.Mol:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"RDKit cannot read this SMILES: {smiles!r}")
    return m


def canonical(smiles: str) -> str:
    """One standard spelling per molecule, so duplicates can be found by text match."""
    return Chem.MolToSmiles(mol(smiles))


def four_descriptors(smiles: str) -> list[float]:
    """The four inputs of the classic linear solubility model.

    logp: how much the molecule prefers oil to water (Crippen estimate).
    mol_weight: mass of one mole of it, in grams.
    rotatable_bonds: single bonds the molecule can twist around.
    aromatic_proportion: share of its non-hydrogen atoms that sit in aromatic rings.
    """
    m = mol(smiles)
    heavy = m.GetNumHeavyAtoms()
    aromatic = sum(1 for a in m.GetAtoms() if a.GetIsAromatic())
    return [
        Crippen.MolLogP(m),
        Descriptors.MolWt(m),
        float(Lipinski.NumRotatableBonds(m)),
        aromatic / heavy if heavy else 0.0,
    ]


def descriptor_matrix(smiles_list) -> np.ndarray:
    return np.array([four_descriptors(s) for s in smiles_list], dtype=float)


def fingerprint_matrix(smiles_list) -> np.ndarray:
    """Morgan fingerprints: 2,048 yes/no flags, each for a small substructure."""
    return np.array([_FP.GetFingerprintAsNumPy(mol(s)) for s in smiles_list], dtype=np.uint8)


def fingerprints(smiles_list):
    return [_FP.GetFingerprint(mol(s)) for s in smiles_list]


def scaffold(smiles: str) -> str:
    """Bemis-Murcko scaffold: the ring systems and the linkers between them.

    Molecules with no ring have an empty scaffold; they all share the group "".
    """
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol(smiles), includeChirality=False)

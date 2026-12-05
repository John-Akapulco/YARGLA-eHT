"""RDKit (facultatif) : géométrie 3D depuis un SMILES, et contrôle croisé avec rdEHTTools.

* rdEHTTools contient une copie de YAeHMOP (mêmes paramètres, même hamiltonien de Wolfsberg–Helmholz pondéré) :
  sur les molécules de tests/data, ses H et S sont identiques bit à bit à ceux de bind, et ses énergies
  orbitalaires, en double précision, coïncident avec eigh(H, S) à 1e-13 eV près (NOTES.md). Ses matrices sont
  rangées comme les fichiers .HAM/.OV de bind : triangle supérieur, diagonale comprise.
* geometry_from_smiles : ETKDG puis MMFF94 (UFF si MMFF n'a pas de paramètres). Atomes lourds dans l'ordre du
  SMILES, puis les H. MMFF peut donner une géométrie peu réaliste pour un système conjugué (azulène à liaisons
  localisées, CO₂ coudé) : à vérifier avant d'interpréter les descripteurs.
"""
from __future__ import annotations

import numpy as np


def _chem():
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdEHTTools
    except ImportError as e:
        raise ImportError("RDKit absent : pip install rdkit") from e
    return Chem, AllChem, rdEHTTools


def geometry_from_smiles(smiles, seed=0xF00D, optimize=True):
    """(symboles, coordonnées Å, charge formelle, avertissements) d'un SMILES."""
    Chem, AllChem, _ = _chem()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"SMILES illisible : {smiles}")
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(mol, p) != 0:
        raise ValueError(f"ETKDG n'a pas trouvé de géométrie pour {smiles}")
    warn = ["géométrie RDKit (ETKDG + champ de forces) : à vérifier pour un système conjugué"]
    if optimize:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
            warn[0] = warn[0].replace("champ de forces", "MMFF94")
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
            warn[0] = warn[0].replace("champ de forces", "UFF")
    xyz = mol.GetConformer().GetPositions()
    return [a.GetSymbol() for a in mol.GetAtoms()], np.asarray(xyz), Chem.GetFormalCharge(mol), warn


def eht_matrices(symbols, xyz, charge=0):
    """H, S (symétrisés), énergies orbitalaires (double précision) et charges de Mulliken de rdEHTTools."""
    Chem, _, rdEHTTools = _chem()
    block = f"{len(symbols)}\n\n" + "\n".join(f"{s} {x:.10f} {y:.10f} {z:.10f}" for s, (x, y, z) in zip(symbols, xyz))
    mol = Chem.MolFromXYZBlock(block)
    if charge:
        mol.GetAtomWithIdx(0).SetFormalCharge(int(charge))     # rdEHTTools compte les électrons par la charge formelle
    ok, res = rdEHTTools.RunMol(mol, keepOverlapAndHamiltonianMatrices=True)
    if not ok:
        raise RuntimeError("rdEHTTools.RunMol a échoué")
    sym = lambda M: np.triu(M) + np.triu(M, 1).T
    return {"H": sym(np.array(res.GetHamiltonian())), "S": sym(np.array(res.GetOverlapMatrix())),
            "eps": np.array(res.GetOrbitalEnergies()), "charges": np.array(res.GetAtomicCharges()),
            "n_electrons": res.numElectrons, "total_energy": res.totalEnergy}


def cross_check(run):
    """Écarts max entre bind (io.BindRun) et rdEHTTools : H, S, ε (contre eigh(H, S) de bind), charges."""
    import scipy.linalg as sl
    d = eht_matrices(run.symbols, run.xyz, run.charge)
    e = sl.eigh(run.H[0], run.S[0], eigvals_only=True)
    out = {"dH": float(np.abs(d["H"] - run.H[0]).max()), "dS": float(np.abs(d["S"] - run.S[0]).max()),
           "deps": float(np.abs(np.sort(d["eps"]) - e).max()), "n_electrons": (d["n_electrons"], run.n_electrons)}
    if run.mulliken_bind is not None:
        out["dQ"] = float(np.abs(d["charges"] - run.mulliken_bind).max())
    return out

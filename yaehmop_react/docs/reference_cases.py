"""Cas de référence reproductibles : recalcule les valeurs citées dans README.md et docs/formulas.md et les compare
aux valeurs attendues (tolérance 0,01). Sortie non nulle si un écart dépasse la tolérance.
   cd yaehmop_react && PYTHONPATH=src python docs/reference_cases.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
from yaehmop_react import core, global_cdft, io, local, response, solid  # noqa: E402

DATA = HERE.parent / "tests" / "data"
bad = 0


def check(label, value, expected, tol=0.01):
    global bad
    ok = abs(value - expected) <= tol
    bad += not ok
    print(f"{'ok ' if ok else 'ÉCART'} {label:48s} {value:9.3f}   attendu {expected:9.3f}")


def mol(name):
    r = io.run_molecule(DATA / f"{name}.xyz")
    return core.from_run(r), r


print("η (eV) des acènes, convention (IP − EA)/2")
for name, eta in (("benzene", 2.249), ("naphthalene", 1.369), ("anthracene", 0.898), ("tetracene", 0.618),
                  ("pentacene", 0.438)):
    check(f"  η {name}", global_cdft.from_solution(mol(name)[0])["eta"], eta)
check("IP aniline (eV)", global_cdft.from_solution(mol("aniline")[0])["IP"], 12.119)

print("Azulène, descripteur dual Δf (Löwdin)")
s, r = mol("azulene")
d = local.from_run(s, r)["dual"]
for k, lab, v in ((0, "C1", -0.290), (4, "C4", 0.176), (6, "C6", 0.243)):
    check(f"  Δf {lab}", d[k], v)

print("Pyridine (option π)")
s, r = mol("pyridine")
d = local.from_run(s, r, pi=True)
check("  f⁺ C2", d["f_plus"][1], 0.181)
check("  f⁺ C4", d["f_plus"][3], 0.328)
L = response.localization_energies(s, r, [1, 2, 3])["L_plus"]
for k, lab, v in ((0, "C2", 3.707), (1, "C3", 3.540), (2, "C4", 4.355)):
    check(f"  L⁺ {lab} (eV, expérimental)", L[k], v)

print("Acroléine (option π) : f⁺ en EHT")
s, r = mol("acrolein")
d = local.from_run(s, r, pi=True)
check("  f⁺ C2", d["f_plus"][1], 0.467)
check("  f⁺ C4", d["f_plus"][3], 0.363)

print("L⁺ (eV, expérimental)")
check("  benzène C1", response.localization_energies(*mol("benzene"), [0])["L_plus"][0], 3.490)
check("  naphtalène C1 (α)", response.localization_energies(*mol("naphthalene"), [0])["L_plus"][0], 2.840)
check("  anthracène C9", response.localization_energies(*mol("anthracene"), [4])["L_plus"][0], 2.124)

print("Aniline, S_E (eV⁻¹, toutes OM)")
s, r = mol("aniline")
SE = response.superdelocalizability(s)["S_E"]
for k, lab, v in ((2, "ortho", 0.901), (3, "méta", 0.819), (4, "para", 0.890)):
    check(f"  S_E {lab}", SE[k], v)

print("Solides")
SOL = DATA / "solids"
d, _ = solid.reactivity(solid.run_crystal(SOL / "NaCl.POSCAR", (4, 4, 4)))
check("  NaCl Q Löwdin Na", d["Q_lowdin"][0], 0.092)
check("  NaCl Q Mulliken Na", d["Q_mulliken"][0], 0.570)
check("  NaCl f⁻ Cl", d["f_minus"][1], 0.992)
check("  NaCl f⁺ Na", d["f_plus"][0], 0.624)
d, _ = solid.reactivity(solid.run_crystal(SOL / "C.POSCAR", (4, 4, 4)))
check("  diamant gap EHT (eV)", d["gap"], 4.969)
d, _ = solid.reactivity(solid.run_crystal(SOL / "Na.POSCAR", (8, 8, 8)))
check("  Na cc s_local (états/eV/maille/atome)", d["s_local"][0], 0.692)
d, _ = solid.reactivity(solid.run_crystal(SOL / "Al.POSCAR", (10, 10, 10)))
check("  Al cfc DOS(E_F) (états/eV/maille)", d["S"], 0.362)

print(f"\n{bad} écart(s)")
sys.exit(1 if bad else 0)

#!/usr/bin/env python3
"""Test de l'analyse par fragments (poscar2bind.py --fragments, bind FMO / FCO, yargla-eht).

  * éthylène (0D) découpé en deux CH2 : la DOS projetée sur les 12 orbitales de fragments intègre les 12 électrons,
    les occupations des orbitales de fragments font 12, les lignes de la matrice de charge OM x OF font 1, les deux
    CH2 sont identiques et neutres, et l'orbitale π (OM la plus haute occupée) est faite des deux orbitales p (n°4) ;
  * CO sur Ni(100) c(2x2) (2D, fragments « auto » : Ni4 | CO, CO coupé par le bord de la maille) : CO déroulé (C–O =
    1,15 Å dans l'entrée), charges des fragments opposées, occupations de CO = 10 − charge, donation 5σ et
    rétrodonation 2π*, lignes des matrices FCO de somme 1 à chaque point k ; les fragments ne changent pas le calcul
    (même E_F et même énergie qu'un calcul sans fragments) ;
  * coefficients des FCO (dessins de la page) : avec un seul fragment couvrant la maille, chaque FCO coïncide avec
    une orbitale cristalline, aux points k de la galerie (coefficients complexes).

  tests/check_frag.py [DOSSIER]       (EHT_BIND : exécutable bind ; Python avec ASE)
Code de sortie 0 si tout est conforme.
"""
import json
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
from ase import Atoms
from ase.build import fcc100, make_supercell, molecule
from ase.io import write

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P2B = os.path.join(ROOT, "scripts", "poscar2bind.py")
EHTVIEW = os.path.join(ROOT, "bin", "yargla-eht")
BIND = os.environ.get("EHT_BIND") or os.path.expanduser("~/codes/yaehmop/tightbind/build/bind")
os.environ["EHT_BIND"] = BIND
work = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp(prefix="eht_frag.")
os.makedirs(work, exist_ok=True)
os.chdir(work)
fails = 0


def chk(label, ok, info=""):
    global fails
    fails += not ok
    print(f"  [{'ok' if ok else 'ÉCART'}] {label:64s} {info}")


def run(struct, name, *opts, view=True):
    subprocess.run([sys.executable, P2B, struct, "-o", name + ".bind", *opts], check=True, capture_output=True)
    subprocess.run([BIND, name + ".bind"], check=True, capture_output=True)
    out = open(name + ".bind.out").read()
    res = {"ef": float(re.search(r"#Fermi_Energy:\s*(\S+)", out).group(1)),
           "eav": float(re.search(r"#Average Energy:\s*(\S+)", out).group(1))}
    if view:
        subprocess.run([EHTVIEW, name + ".bind"], check=True, capture_output=True)
        t = open(name + "_view.html").read()
        s = t.index("const DATA = ") + len("const DATA = ")
        res["D"] = json.loads(t[s:t.index("};", s) + 1])
    return res


write("ethylene.xyz", molecule("C2H4"))
s = fcc100("Ni", size=(1, 1, 2), a=3.52, vacuum=7.5, orthogonal=True)
s = make_supercell(s, [[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
top = int(np.argmax(s.positions[:, 2]))
x, y, z = s.positions[top]
s += Atoms("CO", positions=[[x, y, z + 1.80], [x, y, z + 2.95]])
s.center(vacuum=7.5, axis=2)
s.pbc = True
c = s.cell[2, 2]
s.positions[:, 2] += 0.98 * c - s.positions[-2, 2]   # C à z = 0,98 : O passe de l'autre côté de la maille
s.wrap()
assert s.get_scaled_positions()[-1, 2] < 0.1, "CO devrait être coupé par le bord de la maille"
write("CO_Ni100.POSCAR", s, format="vasp", direct=True)

print("Molécule : éthylène = CH2 + CH2")
r = run("ethylene.xyz", "eth", "--fragments", "1,3,4;2,5,6")
F, D = r["D"]["frag"], r["D"]
pd = sum(D["dos"]["proj"][i]["int_EF"] for i, g in F["pdos"])
chk("DOS projetée sur les 12 OF intégrée jusqu'à E_F = 12 e⁻", abs(pd - 12) < 1e-3, f"{pd:.4f}")
occ = sum(o["occ"] for o in F["fmo"])
chk("somme des occupations des OF = 12", abs(occ - 12) < 1e-3, f"{occ:.4f}")
rows = [sum(q) for q in F["mol"]["q"]]
chk("matrice de charge OM x OF : lignes de somme 1", max(abs(x - 1) for x in rows) < 2e-3, f"{min(rows):.4f}–{max(rows):.4f}")
f1 = [o for o in F["fmo"] if o["f"] == 0]
f2 = [o for o in F["fmo"] if o["f"] == 1]
chk("les deux CH2 ont les mêmes orbitales", all(abs(a["e"] - b["e"]) < 1e-4 for a, b in zip(f1, f2)))
chk("fragments neutres", all(abs(f["charge"]) < 1e-3 for f in F["fragments"]))
homo = max(i for i, o in enumerate(F["mol"]["occ"]) if o > 1)
q = F["mol"]["q"][homo]
chk("OM π (HOMO) = OF n°4 de chaque CH2 (p perpendiculaire)", q[3] > 0.45 and q[9] > 0.45, f"{q[3]:.3f} + {q[9]:.3f}")

print("Solide 2D : CO / Ni(100) c(2x2), fragments auto")
r = run("CO_Ni100.POSCAR", "coni", "--fragments", "auto", "--kmesh", "8", "8")
r0 = run("CO_Ni100.POSCAR", "coni0", "--kmesh", "8", "8", view=False)
F = r["D"]["frag"]
chk("fragments auto : Ni4 | CO", [f["formula"] for f in F["fragments"]] == ["Ni4", "CO"])
chk("Ni4 étendu, CO fini", [f["finite"] for f in F["fragments"]] == [False, True])
pos = {i: l.split() for i, l in enumerate(open("coni.bind").read().split("\n"))}
c_o = [list(map(float, l.split()[2:5])) for l in open("coni.bind").read().split("\n")
       if re.match(r"\s+[56] [CO] ", l)]
dco = float(np.linalg.norm(np.subtract(c_o[0], c_o[1])))
chk("CO déroulé (C–O dans l'entrée)", abs(dco - 1.15) < 1e-6, f"{dco:.4f} Å")
qs = [f["charge"] for f in F["fragments"]]
chk("charges des fragments opposées", abs(sum(qs)) < 5e-3, f"{qs[0]:+.4f} {qs[1]:+.4f}")
oco = sum(o["occ"] for o in F["fmo"] if o["f"] == 1)
chk("occupations de CO = 10 − charge de CO", abs(oco - (10 - qs[1])) < 5e-3, f"{oco:.4f}")
co = [o for o in F["fmo"] if o["f"] == 1]
chk("donation : 5σ (n°5) perd des électrons", co[4]["occ"] < co[4]["occ0"] - 0.2, f"{co[4]['occ0']:.2f} → {co[4]['occ']:.3f}")
chk("rétrodonation : 2π* (n°6, 7) en reçoit", co[5]["occ"] + co[6]["occ"] > 0.05, f"{co[5]['occ'] + co[6]['occ']:.3f}")
ok = all(max(abs(sum(row) - 1) for row in K["q"]) < 2e-3 for K in F["fco"])
chk(f"matrices FCO : lignes de somme 1 aux {len(F['fco'])} points k", ok and len(F["fco"]) > 0)
chk("les fragments ne changent pas le calcul (E_F, énergie moyenne)",
    abs(r["ef"] - r0["ef"]) < 1e-6 and abs(r["eav"] - r0["eav"]) < 1e-6, f"{r['ef']:.6f} / {r0['ef']:.6f}")

print("Solide 3D : cristal de N2 (deux molécules, l'une coupée par le bord selon a)")
a = 4.5
n2 = Atoms("N4", positions=[[-0.55, 0, 0], [0.55, 0, 0], [a / 2, a / 2 - 0.55, a / 2], [a / 2, a / 2 + 0.55, a / 2]],
           cell=[a, a, a], pbc=True)
n2.wrap()
write("N2_cristal.POSCAR", n2, format="vasp", direct=True)
write("N2.xyz", Atoms("N2", positions=[[0, 0, 0], [1.10, 0, 0]]))
r = run("N2_cristal.POSCAR", "n2c", "--fragments", "auto", "--kmesh", "4", "4", "4", "--no-band")
F = r["D"]["frag"]
chk("fragments auto : deux N2 finis", [f["formula"] for f in F["fragments"]] == ["N2", "N2"]
    and all(f["finite"] for f in F["fragments"]))
subprocess.run([sys.executable, P2B, "N2.xyz", "-o", "n2iso.bind", "--no-coop"], check=True, capture_output=True)
subprocess.run([BIND, "n2iso.bind"], check=True, capture_output=True)
txt = open("n2iso.bind.out").read()
blk = txt[txt.index("Energies (in eV)"):]
e_iso = [float(l.split(">")[1].split()[0]) for l in blk.split("\n")[1:9]]
e_f = [o["e"] for o in F["fmo"] if o["f"] == 0]
chk("OF du N2 coupé par le bord = OM de N2 isolé (fragment déroulé)",
    np.allclose(sorted(e_f), sorted(e_iso), atol=1e-3), f"écart max {max(abs(x - y) for x, y in zip(sorted(e_f), sorted(e_iso))):.1e} eV")

# coefficients des FCO (dessins) : avec un seul fragment couvrant toute la maille, chaque FCO est une orbitale
# cristalline ; on compare, à chaque point k de la galerie (coefficients complexes hors de Γ), le vecteur des
# coefficients de la FCO à l'espace des orbitales cristallines de même énergie
r = run("N2_cristal.POSCAR", "n2one", "--fragments", "N", "--kmesh", "4", "4", "4")
F, D = r["D"]["frag"], r["D"]
worst, nk, imax = 1.0, 0, 0.0
for K in F["fco"]:
    ko = next((q for q in D["korb"] if np.allclose(q["k"], K["k"], atol=1e-5)), None)
    if ko is None or "cr" not in K:
        worst = 0.0
        continue
    nk += 1
    c = np.array(K["cr"]) + 1j * np.array(K["ci"])
    m = np.array(ko["re"]) + 1j * np.array(ko["im"])
    imax = max(imax, float(np.abs(K["ci"]).max()))
    for i, e in enumerate(K["fe"]):
        B = m[[j for j, ej in enumerate(ko["E"]) if abs(ej - e) < 1e-3]]
        if not len(B):
            worst = 0.0
            continue
        Q, _ = np.linalg.qr((B / np.linalg.norm(B, axis=1)[:, None]).T)
        worst = min(worst, float(np.linalg.norm(Q.conj().T @ (c[i] / np.linalg.norm(c[i])))))
chk(f"coefficients des FCO (un seul fragment) = orbitales cristallines, {nk} points k",
    nk > 1 and imax > 0.1 and worst > 0.999, f"recouvrement min {worst:.5f}, max|Im c| {imax:.2f}")
print(f"\n{'tout est conforme' if not fails else f'{fails} écart(s)'}  (dossier : {work})")
sys.exit(1 if fails else 0)

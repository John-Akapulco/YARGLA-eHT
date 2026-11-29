#!/usr/bin/env python3
"""Test de poscar2bind.py en 0D, 1D et 2D, et de l'orientation des liaisons du COOP.

Chaque cas compare deux calculs qui doivent donner le même résultat :
  * graphène 2D, plan (a, b), c oblique, contre le même feuillet dans le plan (b, c) ;
  * graphène 2D contre le même feuillet calculé en 3D avec 15 Å de vide ;
  * chaîne H 1D selon c (POSCAR) contre la chaîne écrite à la main selon x (01_chaine_H) ;
  * benzène 0D (« Molecular », molécule coupée par le bord de la boîte) contre la boîte 3D au seul point Γ ;
  * eau lue dans un fichier xyz (sans maille) : 0D détecté ;
  * chaîne et couche sans vide (XYZ + vecteurs de répétition, --vectors ou vectors="..." dans le fichier) contre les
    mêmes calculs à partir d'un POSCAR avec vide ;
  * diamant : COOP C–C moyen sur les 4 liaisons = COOP d'une liaison seule (sans le correctif
    bind_canonical_bond, bind donnait la moitié).

  tests/check_dim.py [DOSSIER]       (EHT_BIND : exécutable bind ; Python avec ASE)
Code de sortie 0 si tout est conforme.
"""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.io import write

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P2B = os.path.join(ROOT, "scripts", "poscar2bind.py")
BIND = os.environ.get("EHT_BIND") or os.path.expanduser("~/codes/yaehmop/tightbind/build/bind")
work = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp(prefix="eht_dim.")
os.makedirs(work, exist_ok=True)
os.chdir(work)
fails = 0


def run(struct, name, *opts):
    r = subprocess.run([sys.executable, P2B, struct, "-o", name + ".bind", *opts],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"poscar2bind.py {struct} : {r.stderr}")
    subprocess.run([BIND, name + ".bind"], capture_output=True, check=True)
    out = open(name + ".bind.out").read()
    ef = float(re.search(r"#Fermi_Energy:\s*(\S+)", out).group(1))
    eav = float(re.search(r"#Average Energy:\s*(\S+)", out).group(1))
    coop = [float(x) for x in re.findall(r"^\(\d+\) Between atoms .*: (\S+)$", out, re.M)]
    head = [l for l in r.stdout.splitlines() if l.startswith("periodicity")]
    return {"ef": ef, "eav": eav, "coop": coop, "info": head[0] if head else ""}


def same(label, x, y, tol=1e-5):
    global fails
    ok = np.allclose(x, y, atol=tol)
    fails += not ok
    print(f"  [{'ok' if ok else 'ÉCART'}] {label:58s} {np.round(x, 6)}  /  {np.round(y, 6)}")


def has(label, text, sub):
    global fails
    ok = sub in text
    fails += not ok
    print(f"  [{'ok' if ok else 'ÉCART'}] {label:58s} {text}")


a = 2.46
g = Atoms("C2", scaled_positions=[[1/3, 2/3, 0.99], [2/3, 1/3, 0.99]],
          cell=[[a, 0, 0], [-a/2, a*np.sqrt(3)/2, 0], [0.8, 0.5, 15.0]], pbc=True)
write("graphene_ab.POSCAR", g, format="vasp", direct=True)
g2 = Atoms("C2", scaled_positions=[[0, 1/3, 2/3], [0, 2/3, 1/3]],
           cell=[[15.0, 0.3, 0.2], [0, a, 0], [0, -a/2, a*np.sqrt(3)/2]], pbc=True)
write("graphene_bc.POSCAR", g2, format="vasp", direct=True)
write("Hchain_c.POSCAR", Atoms("H", positions=[[5, 5, 0]], cell=[10, 10, 2.0], pbc=True), format="vasp")
b = molecule("C6H6"); b.cell = [15, 15, 15]; b.pbc = True; b.wrap()               # benzène coupé par le bord
write("benzene_box.POSCAR", b, format="vasp", direct=True)
write("h2o.xyz", molecule("H2O"))
write("diamond.POSCAR", Atoms("C2", scaled_positions=[[0, 0, 0], [.25, .25, .25]],
                              cell=[[0, 1.7835, 1.7835], [1.7835, 0, 1.7835], [1.7835, 1.7835, 0]],
                              pbc=True), format="vasp", direct=True)

print("2D : graphène")
r1 = run("graphene_ab.POSCAR", "g_ab", "--cohp", "--kmesh", "10", "10")
r2 = run("graphene_bc.POSCAR", "g_bc", "--cohp", "--kmesh", "1", "10", "10")
r3 = run("graphene_ab.POSCAR", "g_3d", "--cohp", "--dim", "3", "--kmesh", "10", "10", "1")
has("détection automatique (vide selon c)", r1["info"], "2D (ab periodic")
has("détection automatique (vide selon a)", r2["info"], "2D (bc periodic")
same("E_F, énergie moyenne : plan (a, b) / plan (b, c)", [r1["ef"], r1["eav"]], [r2["ef"], r2["eav"]])
same("COOP et HP C–C : plan (a, b) / plan (b, c)", r1["coop"], r2["coop"])
same("E_F, énergie moyenne : 2D / 3D avec vide", [r1["ef"], r1["eav"]], [r3["ef"], r3["eav"]])
same("COOP et HP C–C : 2D / 3D avec vide", r1["coop"], r3["coop"])

print("1D : chaîne H, a = 2 Å")
r1 = run("Hchain_c.POSCAR", "h_c", "--kmesh", "40", "--rcut-overlap", "14", "--rcut", "2.1")
ref = os.path.join(work, "H_chaine_2A.bind")
txt = open(os.path.join(ROOT, "examples", "01_chaine_H", "H_chaine_2A.bind")).read()
open(ref, "w").write(txt)
subprocess.run([BIND, ref], capture_output=True, check=True)
out = open(ref + ".out").read()
eref = [float(re.search(p, out).group(1)) for p in (r"#Fermi_Energy:\s*(\S+)", r"#Average Energy:\s*(\S+)")]
has("détection automatique (chaîne selon c)", r1["info"], "1D (c periodic")
same("E_F, énergie moyenne : POSCAR selon c / entrée à la main", [r1["ef"], r1["eav"]], eref)

print("Sans vide : vecteurs de répétition (XYZ)")
open("Hchain.xyz", "w").write("1\nchaine H\nH 0 0 0\n")
open("graphene_vec.xyz", "w").write(f'2\ngraphene vectors="{a} 0 0; {-a/2} {a*np.sqrt(3)/2} 0"\n'
                                     f"C 0 {a/np.sqrt(3)} 0\nC {a/2} {a/(2*np.sqrt(3))} 0\n")
r1 = run("Hchain.xyz", "h_vec", "--vectors", "0 0 2.0", "--kmesh", "40", "--rcut-overlap", "14", "--rcut", "2.1")
has("chaîne : --vectors → 1D", r1["info"], "1D (a periodic; repetition vectors")
same("E_F, énergie moyenne : XYZ + vecteur / entrée à la main", [r1["ef"], r1["eav"]], eref)
r1 = run("graphene_vec.xyz", "g_vec", "--cohp", "--kmesh", "10", "10")
r2 = run("graphene_ab.POSCAR", "g_ab2", "--cohp", "--kmesh", "10", "10")
has("couche : vectors=\"...\" dans le fichier → 2D", r1["info"], "2D (ab periodic; repetition vectors")
same("E_F, énergie moyenne : XYZ + vecteurs / POSCAR avec vide", [r1["ef"], r1["eav"]], [r2["ef"], r2["eav"]])
same("COOP et HP C–C : XYZ + vecteurs / POSCAR avec vide", r1["coop"], r2["coop"])
txt = open("g_vec.bind").read()
has("bind reçoit 2 vecteurs (Lattice 2), pas de 3e", "Lattice\n2" if "Lattice\n2\n" in txt else "?", "Lattice")

print("0D : benzène, eau")
r1 = run("benzene_box.POSCAR", "bz_0d", "--cohp")
r2 = run("benzene_box.POSCAR", "bz_3d", "--cohp", "--dim", "3", "--kmesh", "1", "1", "1", "--no-band")
has("détection automatique (boîte de 15 Å)", r1["info"], "0D")
same("E_F, énergie moyenne : Molecular / boîte 3D en Γ", [r1["ef"], r1["eav"]], [r2["ef"], r2["eav"]])
same("COOP et HP C–H, C–C : Molecular / boîte 3D en Γ", r1["coop"], r2["coop"], 1e-4)
r1 = run("h2o.xyz", "h2o", "--cohp")
has("fichier xyz sans maille", r1["info"], "0D (none periodic; no cell")

print("Orientation des liaisons (défaut de bind contourné)")
r1 = run("diamond.POSCAR", "dia", "--cohp", "--kmesh", "8", "8", "8", "--no-band")
lines = open("dia.bind").read().split("\n")
i = lines.index("COOP")
bonds = [l.split() for l in lines[i + 3:] if l.startswith("Atom ")]
one = []
for k, bd in enumerate(bonds):                       # chaque liaison dans son propre groupe
    body = lines[:i] + ["COOP", "1", " ".join(["Atom", "1"] + bd[2:7])] + \
        lines[lines.index("Print"):]
    open(f"dia{k}.bind", "w").write("\n".join(body))
    subprocess.run([BIND, f"dia{k}.bind"], capture_output=True, check=True)
    one.append(float(re.findall(r"^\(1\) Between atoms .*: (\S+)$", open(f"dia{k}.bind.out").read(), re.M)[0]))
same("COOP C–C : moyenne des 4 liaisons / chaque liaison seule", [r1["coop"][0]] * 4, one)

print(f"\n{'tout est conforme' if not fails else f'{fails} écart(s)'}  (dossier : {work})")
sys.exit(1 if fails else 0)

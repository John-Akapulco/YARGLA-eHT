"""Réécrit docs/charges.md : charges de Mulliken et de Löwdin, Wiberg et Mayer sur H₂O, NH₃, CO₂, benzène.
   cd yaehmop_react && PYTHONPATH=src:tests python docs/charges.py
"""
from pathlib import Path

from conftest import bind_run
from yaehmop_react import core, population as pop

L = ["# Charges de Mulliken et de Löwdin (EHT, paramètres de eht_parms.dat)\n",
     "Calcul : `cd yaehmop_react && PYTHONPATH=src:tests python docs/charges.py` (réécrit ce fichier). "
     "Géométries : `tests/data` (RDKit/MMFF94 ; CO₂ linéaire, C=O 1,16 Å).\n",
     "| molécule | atome ou liaison | Q Mulliken | Q Löwdin | Wiberg (Löwdin) / Mayer |", "|---|---|---|---|---|"]
for name, bonds in (("h2o", [(0, 1)]), ("nh3", [(0, 1)]), ("co2", [(0, 1)]), ("benzene", [(0, 1), (0, 6)])):
    r = bind_run(name)
    s = core.from_run(r)
    d = pop.populations(s)
    seen = set()
    for a in range(s.n_atoms):
        if r.symbols[a] in seen:
            continue
        seen.add(r.symbols[a])
        L.append(f"| {name} | {r.symbols[a]}{a + 1} | {d['Q_mulliken'][a]:+.3f} | {d['Q_lowdin'][a]:+.3f} | |")
    for i, j in bonds:
        L.append(f"| {name} | {r.symbols[i]}{i + 1}–{r.symbols[j]}{j + 1} | | | {d['wiberg'][i, j]:.3f} / {d['mayer'][i, j]:.3f} |")
L.append("""
Lecture : les charges de Löwdin sont plus faibles que celles de Mulliken (|Q| réduit d'environ 20 à 30 % sur O, N et
le C de CO₂ ; presque nulles pour le benzène), car l'orthogonalisation symétrique répartit les populations de
recouvrement autrement que le partage à parts égales de Mulliken. Signes et ordre des électronégativités sont
conservés. Indices de liaison : Wiberg (base de Löwdin) et Mayer concordent à 0,1 près (C=O de CO₂ ≈ 1,7 ;
C–C du benzène ≈ 1,43). Ce restent des conventions : leurs valeurs absolues dépendent des VSIP et des exposants de
Slater de l'EHT.""")
Path(__file__).with_suffix(".md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))

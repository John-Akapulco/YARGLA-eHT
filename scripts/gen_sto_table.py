#!/usr/bin/env python3
"""Génère la table des orbitales de Slater (eht_parms.dat de YAeHMOP) en JavaScript.

usage : python3 gen_sto_table.py eht_parms.dat > share/sto_table.js
Chaque entrée : ELEMENT: {s:[n, z1, z2, c1, c2], p:[...], d:[...]}  (z en bohr^-1)
Les lignes dont l'exposant est nul (orbitale non paramétrée) sont ignorées.
"""
import sys

tab = {}
for line in open(sys.argv[1]):
    if line.startswith(';') or not line.strip():
        continue
    f = line.split()
    if len(f) < 11:
        continue
    sym, ang = f[0].upper(), f[5]
    n, z1, z2, c1, c2 = int(f[4]), float(f[7]), float(f[8]), float(f[9]), float(f[10])
    if z1 <= 0 or ang not in "spd":
        continue
    tab.setdefault(sym, {}).setdefault(ang, [n, z1, z2, c1, c2])

out = ["const STO = {"]
for sym in sorted(tab):
    parts = ",".join("%s:[%d,%g,%g,%g,%g]" % (a, *v) for a, v in sorted(tab[sym].items()))
    out.append('  %s:{%s},' % ('"' + sym + '"', parts))
out.append("};")
print("\n".join(out))

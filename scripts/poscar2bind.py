#!/usr/bin/env python3
"""
poscar2bind.py -- convert a crystal structure (POSCAR, CONTCAR, CIF, ... any
format read by ASE) into an input file for YAeHMOP's `bind` program
(extended Hueckel tight-binding), plus a JSON sidecar describing the run.

What is written (syntax from docs/input_file.tex of YAeHMOP and checked on
bind built from github.com/greglandrum/yaehmop, commit 4ded45b):

  * Geometry in Cartesian coordinates (Angstrom), same orientation as the
    input file, so that px/py/pz/d projections refer to the same axes as in
    VASP/LOBSTER.  Three dummy atoms ('&') placed at r1+a, r1+b, r1+c are
    appended: they are the ends of the lattice vectors (bind requires the
    ends to be the highest-numbered atoms).
  * Lattice: dimension 3, number of neighbouring cells per direction chosen
    so that every atom within --rcut-overlap (default 12 A) is included.
  * Electrons: sum of valence electrons read from eht_parms.dat, minus
    --charge.
  * K points: Monkhorst-Pack / Gamma-centred mesh, reduced ONLY by time
    reversal (k = -k, always exact for a real Hamiltonian).  No space-group
    reduction: COOPs of individual bonds then need no symmetry averaging
    (see the warning in the bind manual, keyword COOP).
  * Band: high-symmetry path from ASE (Setyawan-Curtarolo).  bind joins the
    special points in sequence, so for paths with breaks ("...K,UX") the
    jump segment is computed too; it is flagged in the sidecar and dropped
    by bind2csv.py.
  * Projected DOS: per element and angular momentum (s, p, d, f) by default.
  * COOP (overlap population) and, with --cohp, Hamilton population (eHT
    analogue of COHP), one curve per (element pair, distance shell); every
    bond of a shell is averaged.

Usage examples
  python poscar2bind.py POSCAR                       # -> POSCAR.bind
  python poscar2bind.py KC8.cif --kspacing 0.25 --cohp -o KC8.bind
  python poscar2bind.py CONTCAR --kmesh 8 8 8 --bond-scale 1.2 --pdos atom
"""
import argparse
import json
import math
import os
import sys
from collections import OrderedDict

import numpy as np

DEFAULT_PARMS = os.environ.get(
    "YAEHMOP_PARMS",
    os.path.expanduser("~/codes/yaehmop/tightbind/eht_parms.dat"))

L_OF = {"s": 0, "p": 1, "d": 2, "f": 3}
NORB_OF_L = {0: 1, 1: 3, 2: 5, 3: 7}


# --------------------------------------------------------------------------
# eHT parameter file
# --------------------------------------------------------------------------
def read_eht_parms(path):
    """Return {SYMBOL: {"nval": int, "shells": [l, ...]}} from eht_parms.dat.

    A shell whose first exponent is 0 is skipped: bind does the same (checked
    with 'orbital mapping': Al has a d line with zeta=0 and gets s,p only).
    """
    parms = OrderedDict()
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith(";"):
                continue
            tok = line.split()
            if len(tok) < 8:
                continue
            sym, nval, ang, exp1 = tok[0].upper(), int(tok[2]), tok[5].lower(), float(tok[7])
            entry = parms.setdefault(sym, {"nval": nval, "shells": []})
            if ang in L_OF and abs(exp1) > 1e-8 and L_OF[ang] not in entry["shells"]:
                entry["shells"].append(L_OF[ang])
    for e in parms.values():
        e["shells"].sort()
    return parms


def read_custom_parms(path):
    """Custom parameters given in eht_parms.dat format (e.g. copied from a paper):
        SYMBOL Z Nval Nzeta Nquant Ang IP exp1 exp2 coeff1 coeff2
    Returns {SYMBOL: {"nval", "shells", "line"}} where "line" is the same
    element written in the format of bind's 'Parameters' section:
        Sym Z Nval  ns zeta_s IP_s  np zeta_p IP_p  [nd zeta1 IP c1 zeta2 c2]
    (exponents BEFORE energies there; the d double zeta is normalised by bind).
    """
    raw = OrderedDict()
    with open(path) as fh:
        for line in fh:
            line = line.split(";")[0].replace("\u2212", "-")     # « − » typographique des PDF
            tok = line.split()
            if len(tok) < 11 or tok[5].lower() not in L_OF:
                continue
            sym = tok[0].upper()
            e = raw.setdefault(sym, {"Z": int(tok[1]), "nval": int(tok[2]), "sh": {}})
            e["sh"][tok[5].lower()] = {"n": int(tok[4]), "IP": float(tok[6]), "e1": float(tok[7]),
                                       "e2": float(tok[8]), "c1": float(tok[9]), "c2": float(tok[10])}
    out = OrderedDict()
    for sym, e in raw.items():
        sh = e["sh"]
        if "s" not in sh:
            sys.exit(f"--params: {sym} has no s line")
        sname = sym.capitalize()
        f = [sname, str(e["Z"]), str(e["nval"]), f"{sh['s']['n']}", f"{sh['s']['e1']:.4f}", f"{sh['s']['IP']:.4f}"]
        shells = [0]
        if "p" in sh or "d" in sh:
            pp = sh.get("p", {"n": 0, "e1": 0.0, "IP": 0.0})
            f += [f"{pp['n']}", f"{pp['e1']:.4f}", f"{pp['IP']:.4f}"]
            if abs(pp["e1"]) > 1e-8:
                shells.append(1)
        if "d" in sh and abs(sh["d"]["e1"]) > 1e-8:
            d = sh["d"]
            f += [f"{d['n']}", f"{d['e1']:.4f}", f"{d['IP']:.4f}", f"{d['c1']:.4f}", f"{d['e2']:.4f}", f"{d['c2']:.4f}"]
            shells.append(2)
        if "f" in sh:
            sys.exit(f"--params: f orbitals ({sym}) are not handled by poscar2bind")
        out[sym] = {"nval": e["nval"], "shells": shells, "line": " ".join(f)}
    return out


# --------------------------------------------------------------------------
# structure helpers
# --------------------------------------------------------------------------
def to_primitive(atoms, symprec):
    import spglib
    if spglib.__version__.startswith("2.7"):
        sys.exit("spglib 2.7.x is known to give wrong symmetry results; "
                 "install spglib>=2.6,<2.7 (see ~/.claude/CLAUDE.md).")
    from ase import Atoms
    cell = (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers)
    lat, pos, num = spglib.standardize_cell(cell, to_primitive=True,
                                            no_idealize=False, symprec=symprec)
    return Atoms(numbers=num, scaled_positions=pos, cell=lat, pbc=True)


def kmesh_from_spacing(cell, kspacing):
    """VASP-like KSPACING (1/A, 2*pi included): n_i = ceil(|b_i| / kspacing)."""
    rec = 2 * np.pi * np.linalg.inv(cell).T
    return [max(1, int(math.ceil(np.linalg.norm(b) / kspacing))) for b in rec]


def time_reversal_mesh(mesh, gamma_centred):
    """Full mesh reduced by k -> -k.  Returns list of (k_frac, weight)."""
    n = np.array(mesh)
    shift = np.zeros(3) if gamma_centred else (1.0 - (n % 2)) / (2.0 * n)
    seen = OrderedDict()
    for i in range(n[0]):
        for j in range(n[1]):
            for l in range(n[2]):
                k = (np.array([i, j, l]) / n + shift + 0.5) % 1.0 - 0.5  # (-1/2, 1/2]
                key = tuple(np.round(k * 2 * n).astype(int))
                mkey = tuple(np.round(((-k + 0.5) % 1.0 - 0.5) * 2 * n).astype(int))
                if mkey in seen:
                    seen[mkey][1] += 1
                elif key in seen:
                    seen[key][1] += 1
                else:
                    seen[key] = [k, 1]
    return [(v[0], v[1]) for v in seen.values()]


def overlaps_for(cell, rcut):
    """Number of neighbour cells per direction so that every atom within rcut
    of any atom of the cell is inside the included block.  The spacing between
    lattice planes (hkl)=(100),(010),(001) is 1/|b_i| (b without 2 pi)."""
    rec = np.linalg.inv(cell).T
    return [max(1, int(math.ceil(rcut * np.linalg.norm(b))) + 1) for b in rec]


def orbital_table(symbols, parms):
    """Index (1-based) of every orbital, in bind's order: atoms in order,
    s, px, py, pz, then 5 d, then 7 f.  Returns list of (atom_idx, symbol, l)."""
    table = []
    for ia, s in enumerate(symbols):
        for l in parms[s.upper()]["shells"]:
            table += [(ia, s, l)] * NORB_OF_L[l]
    return table


def first_of_shell(orbs, n):
    """Index of the first orbital of the shell that contains orbital n."""
    ia, s, l = orbs[n]
    while n > 0 and orbs[n - 1][0] == ia and orbs[n - 1][2] == l:
        n -= 1
    return n


def contrib_lines(kind, items, per_line=8):
    """Projected-DOS line(s) for bind: 'Orbital 1 1.0, 2 1.0 \\' ...
    bind's reader: tokens are comma-separated; a token ending with a backslash
    means 'continue on next line'.  So no comma before the backslash and no
    trailing blank after it."""
    chunks = [items[i:i + per_line] for i in range(0, len(items), per_line)]
    out = []
    for ic, ch in enumerate(chunks):
        body = ", ".join(f"{c} 1.0" for c in ch)
        if ic == 0:
            body = f"{kind} " + body
        if ic < len(chunks) - 1:
            body += " \\"
        out.append(body)
    return out


def bond_shells(atoms, rcut_of_pair, shell_tol, max_per_shell):
    """Group bonds (i, j, image) by (element pair, distance shell)."""
    from ase.neighborlist import neighbor_list
    rmax = max(rcut_of_pair.values())
    I, J, D, S = neighbor_list("ijdS", atoms, rmax, self_interaction=False)
    sym = atoms.get_chemical_symbols()
    shells = []      # dicts: pair, d, bonds
    for i, j, d, s in sorted(zip(I, J, D, S.tolist()), key=lambda t: t[2]):
        a, b = sorted((sym[i], sym[j]))
        if d > rcut_of_pair[(a, b)]:
            continue
        # keep each bond once: i<j, or i==j / i>j with first non-zero S > 0
        if i > j or (i == j and tuple(s) < (0, 0, 0)):
            continue
        for sh in shells:
            if sh["pair"] == (a, b) and abs(sh["d"] - d) < shell_tol:
                break
        else:
            sh = {"pair": (a, b), "d": float(d), "bonds": []}
            shells.append(sh)
        if not max_per_shell or len(sh["bonds"]) < max_per_shell:
            sh["bonds"].append((int(i), int(j), [int(x) for x in s], float(d)))
    return shells


# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("structure", help="POSCAR/CONTCAR/CIF/... (anything ASE reads)")
    p.add_argument("-o", "--output", help="output .bind file (default: <structure>.bind)")
    p.add_argument("--format", help="ASE format name if it cannot be guessed (e.g. vasp)")
    p.add_argument("--title", help="job title (first line of the input)")
    p.add_argument("--primitive", action="store_true",
                   help="reduce to the standard primitive cell (spglib 2.6)")
    p.add_argument("--symprec", type=float, default=1e-3)
    p.add_argument("--parms", default=DEFAULT_PARMS, help="eht_parms.dat to read valence electrons")
    p.add_argument("--params", help="custom eHT parameters for some elements, in eht_parms.dat format "
                   "(written into the bind input as a 'Parameters' section)")
    p.add_argument("--charge", type=float, default=0.0, help="charge of the cell")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--kmesh", type=int, nargs=3, metavar=("N1", "N2", "N3"))
    g.add_argument("--kspacing", type=float, default=0.30,
                   help="VASP-like KSPACING in 1/A (2 pi included), default 0.30")
    p.add_argument("--mp-shift", action="store_true",
                   help="Monkhorst-Pack (shifted for even n) instead of Gamma-centred")
    p.add_argument("--no-band", action="store_true", help="no band structure")
    p.add_argument("--path", help="band path in ASE notation, e.g. 'GXMG,RX' (default: automatic)")
    p.add_argument("--band-npts", type=int, default=30, help="k points per band segment")
    p.add_argument("--pdos", choices=["element-l", "orbital", "atom", "element", "none"], default="element-l",
                   help="element-l: per element and s/p/d; orbital: per element and px, py, pz, dxy...")
    p.add_argument("--bond-scale", type=float, default=1.20,
                   help="bond if d < scale * (r_cov(A)+r_cov(B)) (ASE covalent radii)")
    p.add_argument("--rcut", type=float, help="fixed bond cutoff in A (overrides --bond-scale)")
    p.add_argument("--max-shells", type=int, default=12, help="max number of COOP curves")
    p.add_argument("--max-per-shell", type=int, default=0,
                   help="max bonds averaged per shell (0 = all)")
    p.add_argument("--shell-tol", type=float, default=0.02, help="A, distance shell tolerance")
    p.add_argument("--cohp", action="store_true",
                   help="also write Hamilton populations (H-Atom) = eHT COHP")
    p.add_argument("--no-coop", action="store_true")
    p.add_argument("--rcut-overlap", type=float, default=12.0,
                   help="A, range of overlaps included (sets the 'Lattice' cell counts)")
    p.add_argument("--extra", action="append", default=[],
                   help="raw text appended to the input (e.g. 'Nonweighted')")
    a = p.parse_args(argv)

    from ase.io import read
    from ase.data import covalent_radii, atomic_numbers

    atoms = read(a.structure, format=a.format)
    if a.primitive:
        atoms = to_primitive(atoms, a.symprec)
    cell = np.array(atoms.cell[:])
    if abs(np.linalg.det(cell)) < 1e-6:
        sys.exit("degenerate or missing cell")
    symbols = atoms.get_chemical_symbols()
    pos = atoms.get_positions()

    parms = read_eht_parms(a.parms)
    custom = read_custom_parms(a.params) if a.params else OrderedDict()
    for sym, c in custom.items():
        parms[sym] = {"nval": c["nval"], "shells": c["shells"]}
    missing = sorted({s for s in symbols if s.upper() not in parms})
    if missing:
        sys.exit(f"no eHT parameters for {missing} in {a.parms}")
    for s in symbols:
        if len(s) > 2:
            sys.exit(f"bind labels are 1-2 characters: {s}")
    nelect = sum(parms[s.upper()]["nval"] for s in symbols) - a.charge
    orbs = orbital_table(symbols, parms)

    out = a.output or (os.path.basename(a.structure) + ".bind")
    nat = len(atoms)
    L = []
    w = L.append
    w(a.title or f"{atoms.get_chemical_formula()} from {os.path.basename(a.structure)}")
    w("; generated by poscar2bind.py -- Cartesian coordinates in Angstrom")
    w("; atoms 1..N are the crystal, the last 3 are dummies (&) = ends of a, b, c")
    w("")
    w("Geometry")
    w(f"{nat + 3}")
    starred = []                                     # éléments à paramètres propres, dans l'ordre
    for i, (s, r) in enumerate(zip(symbols, pos), 1):
        lab = s
        if s.upper() in custom and s.upper() not in starred:
            starred.append(s.upper())
            lab = "*"                                # 1re occurrence : paramètres lus dans « Parameters »
        w(f"{i:4d} {lab:2s} {r[0]:16.10f} {r[1]:16.10f} {r[2]:16.10f}")
    for k in range(3):
        r = pos[0] + cell[k]
        w(f"{nat + 1 + k:4d} &  {r[0]:16.10f} {r[1]:16.10f} {r[2]:16.10f}")
    w("")
    if starred:
        w(f"; paramètres eHT propres, lus dans {os.path.basename(a.params)} (les autres : eht_parms.dat)")
        w("; Sym Z Nval  ns zeta_s IP_s  np zeta_p IP_p  [nd zeta1 IP_d c1 zeta2 c2]")
        w("Parameters")
        for sym in starred:
            w(custom[sym]["line"])
        w("")
    ovl = overlaps_for(cell, a.rcut_overlap)
    w("Lattice")
    w("3")
    w(" ".join(map(str, ovl)))
    for k in range(3):
        w(f"1 {nat + 1 + k}")
    w("")
    w("Electrons")
    w(f"{nelect:g}")
    w("")

    # ---- k points ----------------------------------------------------------
    mesh = a.kmesh or kmesh_from_spacing(cell, a.kspacing)
    kpts = time_reversal_mesh(mesh, gamma_centred=not a.mp_shift)
    w("Average Properties")
    w("")
    w(f"; {'MP' if a.mp_shift else 'Gamma-centred'} mesh {mesh[0]}x{mesh[1]}x{mesh[2]}, "
      "reduced by time reversal only")
    w("K Points")
    w(f"{len(kpts)}")
    for k, wt in kpts:
        w(f"{k[0]: .10f} {k[1]: .10f} {k[2]: .10f} {wt}")
    w("")

    # ---- band path -----------------------------------------------------------
    band = None
    if not a.no_band:
        bp = atoms.cell.bandpath(path=a.path, npoints=0) if a.path else atoms.cell.bandpath(npoints=0)
        sp = bp.special_points
        pts, jump_after = [], []
        from ase.dft.kpoints import parse_path_string
        for labels in parse_path_string(bp.path):
            if pts:
                jump_after.append(len(pts) - 1)   # segment pts[-1] -> next is a jump
            pts += [(lab, [float(x) for x in sp[lab]]) for lab in labels]
        w("Band")
        if jump_after:
            # lu par ehtview : segments (numérotés à partir de 0) qui sont des sauts
            w("; ehtview-jumps: " + " ".join(map(str, jump_after)))
        w(f"{a.band_npts}")
        w(f"{len(pts)}")
        for lab, k in pts:
            w(f"{lab} {k[0]: .8f} {k[1]: .8f} {k[2]: .8f}")
        w("")
        band = {"path": bp.path, "npts_per_segment": a.band_npts,
                "points": [{"label": lab, "k": k} for lab, k in pts],
                "jump_segments": jump_after}

    # ---- projected DOS -------------------------------------------------------
    pdos_meta = []
    if a.pdos != "none":
        projections = []
        if a.pdos == "element-l":
            for el in OrderedDict.fromkeys(symbols):
                for l in parms[el.upper()]["shells"]:
                    idx = [n + 1 for n, (ia, s, ll) in enumerate(orbs) if s == el and ll == l]
                    projections.append(("Orbital", idx, f"{el}-{'spdf'[l]}"))
        elif a.pdos == "orbital":
            names = {0: ["s"], 1: ["px", "py", "pz"], 2: ["dx2y2", "dz2", "dxy", "dxz", "dyz"],
                     3: [f"f{m}" for m in range(1, 8)]}
            for el in OrderedDict.fromkeys(symbols):
                for l in parms[el.upper()]["shells"]:
                    first = [n for n, (ia, s, ll) in enumerate(orbs) if s == el and ll == l]
                    for m, nm in enumerate(names[l]):
                        # orbitale m de la couche l de chaque atome de l'élément
                        idx = [n + 1 for n in first if (n - first_of_shell(orbs, n)) == m]
                        projections.append(("Orbital", idx, f"{el}-{nm}"))
        elif a.pdos == "element":
            for el in OrderedDict.fromkeys(symbols):
                idx = [i + 1 for i, s in enumerate(symbols) if s == el]
                projections.append(("Atom", idx, el))
        else:
            for i, s in enumerate(symbols, 1):
                projections.append(("Atom", [i], f"{s}{i}"))
        w("Projected DOS")
        w(f"{len(projections)}")
        for kind, idx, lab in projections:
            w(f"; {lab}")
            for line in contrib_lines(kind, idx):
                w(line)
            pdos_meta.append({"label": lab, "type": kind, "contributions": idx})
        w("")

    # ---- COOP / COHP ---------------------------------------------------------
    coop_meta = []
    if not a.no_coop:
        els = sorted(set(symbols))
        rc = {}
        for x in els:
            for y in els:
                pair = tuple(sorted((x, y)))
                rc[pair] = a.rcut if a.rcut else a.bond_scale * (
                    covalent_radii[atomic_numbers[x]] + covalent_radii[atomic_numbers[y]])
        shells = bond_shells(atoms, rc, a.shell_tol, a.max_per_shell)[: a.max_shells]
        if shells:
            kinds = ["Atom"] + (["H-Atom"] if a.cohp else [])
            lines, which = [], 0
            for kind in kinds:
                for sh in shells:
                    which += 1
                    for (i, j, s, d) in sh["bonds"]:
                        lines.append(f"{kind:6s} {which:3d} {i + 1:4d} {j + 1:4d}  {s[0]:2d} {s[1]:2d} {s[2]:2d}"
                                     f"   ; d = {d:.4f}")
                    coop_meta.append({"which": which,
                                      "quantity": "COOP" if kind == "Atom" else "HP",
                                      "pair": "-".join(sh["pair"]),
                                      "d": round(sh["d"], 4), "nbonds": len(sh["bonds"]),
                                      "label": f"{'COOP' if kind == 'Atom' else 'HP'} "
                                               f"{'-'.join(sh['pair'])} {sh['d']:.3f}"})
            w("COOP")
            w(f"; type which atom1 atom2  cell(a b c) -- {len(shells)} shell(s)")
            w(f"{len(lines)}")
            # the distance goes on a comment line of its own (safer for bind's reader)
            for l in lines:
                body, comment = l.split(";")
                w(f";{comment}")
                w(body.rstrip())
            w("")
        else:
            print("warning: no bond found below the cutoff, no COOP written", file=sys.stderr)

    w("Print")
    w("orbital mapping")
    w("End_Print")
    for x in a.extra:
        w(x)
    w("")

    with open(out, "w") as fh:
        fh.write("\n".join(L))

    meta = {
        "generator": "poscar2bind.py",
        "source": os.path.abspath(a.structure),
        "formula": atoms.get_chemical_formula(),
        "cell": cell.tolist(),
        "reciprocal_cell_2pi": (2 * np.pi * np.linalg.inv(cell).T).tolist(),
        "symbols": symbols,
        "positions": pos.tolist(),
        "electrons": nelect,
        "custom_params": {sym: custom[sym]["line"] for sym in starred},
        "kmesh": list(map(int, mesh)), "nkpts_irreducible": len(kpts),
        "overlap_cells": ovl,
        "orbitals": [{"index": n + 1, "atom": ia + 1, "symbol": s, "l": "spdf"[l]}
                     for n, (ia, s, l) in enumerate(orbs)],
        "band": band,
        "pdos": pdos_meta,
        "coop": coop_meta,
    }
    with open(out + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    print(f"wrote {out}  ({nat} atoms, {len(orbs)} orbitals, {nelect:g} e-, "
          f"mesh {mesh} -> {len(kpts)} k, {len(pdos_meta)} PDOS, {len(coop_meta)} COOP/HP curves)")
    print(f"wrote {out}.meta.json")


if __name__ == "__main__":
    main()

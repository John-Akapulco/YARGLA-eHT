#!/usr/bin/env python3
"""
poscar2bind.py -- convert a crystal structure (POSCAR, CONTCAR, CIF, ... any
format read by ASE) into an input file for YAeHMOP's `bind` program
(extended Hueckel tight-binding), plus a JSON sidecar describing the run.

What is written (syntax from docs/input_file.tex of YAeHMOP and checked on
bind built from github.com/greglandrum/yaehmop, commit 4ded45b):

  * Periodicity (--dim / --periodic): 3D crystal, 2D slab or layer, 1D
    chain or wire, or 0D molecule/cluster.  By default a lattice direction
    is taken as non-periodic when the structure leaves a vacuum gap of at
    least --vacuum (6 A) along it (slab or molecule in a VASP box); files
    without a cell (xyz, mol...) are molecules.  Along non-periodic
    directions the atoms are unwrapped so that the slab/molecule is not cut
    by the cell boundary.
  * Geometry in Cartesian coordinates (Angstrom), same orientation as the
    input file, so that px/py/pz/d projections refer to the same axes as in
    VASP/LOBSTER.  One dummy atom ('&') per periodic direction, at r1+a,
    r1+b, r1+c, is appended: they are the ends of the lattice vectors (bind
    requires the ends to be the highest-numbered atoms).  0D: keyword
    'Molecular', no dummy atom, no Lattice, no k points, no band.
  * Chains and layers without vacuum (--vectors, or vectors="..." on the
    comment line of an XYZ file): the atoms of one repeat unit, without a
    cell, plus 1 (chain), 2 (layer) or 3 repetition vectors in Angstrom.  The
    calculation is then 1D, 2D or 3D along those vectors only; no vacuum and
    no third cell vector are needed.
  * Lattice: dimension 1, 2 or 3; bind's lattice vectors are the periodic
    directions in the order a, b, c (e.g. --periodic ac -> vectors a, c).
    Number of neighbouring cells per direction chosen so that every atom
    within --rcut-overlap (default 12 A) is included.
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
  python poscar2bind.py graphene_slab.POSCAR        # vacuum along c -> 2D (a, b)
  python poscar2bind.py chain.POSCAR --periodic c   # 1D chain along c
  python poscar2bind.py benzene.xyz                 # molecule (0D)
  python poscar2bind.py H.xyz --vectors "2 0 0"      # H chain, a = 2 A (1D, no vacuum)
  python poscar2bind.py graphene.xyz                 # 2D if its comment line has
                                                     #   vectors="2.46 0 0; -1.23 2.130422 0"
  python poscar2bind.py graphite.POSCAR --dim 3     # force 3D (default when no vacuum)
"""
import argparse
import json
import math
import os
import re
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


AXES = "abc"


def sub_reciprocal(vecs):
    """Reciprocal vectors (without 2 pi) of the lattice spanned by the rows of
    vecs (1, 2 or 3 vectors), inside that sub-space: B = (A A^T)^-1 A, so that
    a_i . b_j = delta_ij.  For 3 vectors this is inv(cell).T."""
    A = np.array(vecs, dtype=float).reshape(-1, 3)
    return np.linalg.solve(A @ A.T, A)


def parse_vectors(txt):
    """'ax ay az; bx by bz' (or 3, 6, 9 numbers) -> list of 1 to 3 vectors (A)."""
    parts = [p for p in re.split(r"[;|]", txt) if p.strip()]
    nums = [[float(x) for x in p.replace(",", " ").split()] for p in parts]
    if len(nums) == 1 and len(nums[0]) in (6, 9):
        nums = [nums[0][i:i + 3] for i in range(0, len(nums[0]), 3)]
    if not 1 <= len(nums) <= 3 or any(len(v) != 3 for v in nums):
        raise ValueError(f"repetition vectors: 1 to 3 groups of 3 numbers separated by ';', got {txt!r}")
    return nums


def vectors_from_xyz(path):
    """Repetition vectors written on the comment line of an XYZ file: vectors="ax ay az; bx by bz"."""
    try:
        with open(path) as fh:
            fh.readline()
            comment = fh.readline()
    except (OSError, UnicodeDecodeError):
        return None
    m = re.search(r'\b(?:vectors|vecteurs)\s*=\s*"([^"]*)"', comment, re.I)
    return parse_vectors(m.group(1)) if m else None


def with_repeat_vectors(atoms, vectors, margin):
    """Cell of a chain or layer given by its repetition vectors: the periodic vectors first, then (internal
    only, never sent to bind) vectors perpendicular to them, long enough to leave a vacuum of 'margin' A."""
    P = np.array(vectors, dtype=float)
    k = len(P)
    if np.linalg.matrix_rank(P, tol=1e-6) < k:
        sys.exit("repetition vectors: they must be linearly independent")
    if min(np.linalg.norm(P, axis=1)) < 0.5:
        sys.exit("repetition vectors: each must be at least 0.5 A long")
    cell = np.zeros((3, 3))
    cell[:k] = P
    pos = atoms.get_positions()
    for ax, u in zip(range(k, 3), np.linalg.svd(P)[2][k:]):
        pr = pos @ u
        cell[ax] = u * (pr.max() - pr.min() + margin)
    if np.linalg.det(cell) < 0:
        if k == 3:
            sys.exit("repetition vectors: three vectors must form a right-handed set (a, b, c)")
        cell[2] *= -1                                  # vecteur interne : son sens est libre
    atoms.set_cell(cell)
    atoms.pbc = [ax < k for ax in range(3)]
    return atoms


def vacuum_gaps(cell, frac):
    """Largest empty slab (A) along each lattice direction, and the fractional
    coordinate just after it (where the structure starts).  Measured between
    atomic centres, perpendicular to the lattice planes (spacing 1/|b_i|)."""
    rec = np.linalg.inv(cell).T
    gaps, starts = [], []
    for i in range(3):
        f = np.sort(frac[:, i] % 1.0)
        d = np.diff(np.append(f, f[0] + 1.0))
        j = int(np.argmax(d))
        gaps.append(float(d[j]) / np.linalg.norm(rec[i]))
        starts.append(float(f[(j + 1) % len(f)]))
    return gaps, starts


# Minimum de points k par direction en 1D et 2D (mode KSPACING) : la DOS est une somme de gaussiennes centrées sur
# les niveaux aux points k ; une chaîne de 2 A n'aurait sinon que 11 points (6 après k = -k), espacés de ~0.4 eV au
# milieu de la bande.  yargla-eht intègre la DOS par la méthode des tétraèdres (segments, triangles) : bords de bande
# exacts ; une grille assez fine rend les marches de l'interpolation linéaire invisibles.  Rapide en basse dimension.
KMIN_LOWDIM = {1: 400, 2: 48}


def kmesh_from_spacing(bvecs, kspacing):
    """VASP-like KSPACING (1/A, 2*pi included): n_i = ceil(|b_i| / kspacing),
    b_i reciprocal vectors (without 2 pi) of the periodic directions; at least
    KMIN_LOWDIM[dim] points per direction for a chain (1D) or a layer (2D)."""
    nmin = KMIN_LOWDIM.get(len(bvecs), 1)
    return [max(nmin, int(math.ceil(2 * np.pi * np.linalg.norm(b) / kspacing))) for b in bvecs]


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


def overlaps_for(bvecs, rcut):
    """Number of neighbour cells per periodic direction so that every atom
    within rcut of any atom of the cell is inside the included block.  The
    spacing between lattice planes (or lines, in 2D) is 1/|b_i| (b without
    2 pi, reciprocal of the periodic sub-lattice)."""
    return [max(1, int(math.ceil(rcut * np.linalg.norm(b))) + 1) for b in bvecs]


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


def bind_canonical_bond(i, j, s):
    """Write the bond (atom i in cell 0, atom j in cell s) with the cell vector
    bind expects, swapping the atoms when needed: (j, i, -s) is the same bond.

    bind (COOP_stuff.c, gen_avg_COOPs) flips a 'negative' cell vector with
    intercell_COOP_check() only for the FIRST bond of a 'which' group; the
    other bonds of the group with a negative vector then contribute ZERO to
    the COOP / Hamilton population (checked on diamond: 2 bonds out of 4 lost,
    group average 0.393 instead of 0.785).  Same test as intercell_COOP_check:
    negative if z < 0, or z == 0 and y < 0, or z == y == 0 and x < 0."""
    x, y, z = s
    if z < 0 or (z == 0 and (y < 0 or (y == 0 and x < 0))):
        return j, i, [-x, -y, -z]
    return i, j, list(s)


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


NONMETALS = {"H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As", "Se", "Br",
             "Kr", "Sb", "Te", "I", "Xe", "At", "Rn"}


def Atoms_formula(syms):
    """Hill-like formula of a list of symbols, in order of first appearance: C O -> CO, H H C C -> H2C2."""
    cnt = OrderedDict()
    for s in syms:
        cnt[s] = cnt.get(s, 0) + 1
    return "".join(f"{s}{n if n > 1 else ''}" for s, n in cnt.items())


def int_ranges(nums):
    """[1,2,3,5,7,8] -> '1-3, 5, 7-8' (bind accepts ranges with a hyphen)."""
    nums, out, i = sorted(nums), [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(f"{nums[i]}-{nums[j]}" if j > i else f"{nums[i]}")
        i = j + 1
    return ",".join(out)


HH_BOND = 1.1          # A : seuil de liaison H–H (H3-, liaisons à trois centres)


def pair_cutoffs(symbols, rcut, bond_scale):
    """Bond cutoff for each element pair: rcut, or bond_scale * (r_cov A + r_cov B)."""
    from ase.data import covalent_radii, atomic_numbers
    els = sorted(set(symbols))
    rc = {}
    for x in els:
        for y in els:
            rc[tuple(sorted((x, y)))] = rcut if rcut else bond_scale * (
                covalent_radii[atomic_numbers[x]] + covalent_radii[atomic_numbers[y]])
    # H–H : la règle des rayons covalents (0,74 A) ignorerait les liaisons allongées (H3-, liaisons à trois centres,
    # dihydrogène coordonné) ; on va jusqu'à HH_BOND = 1,1 A
    if not rcut and ("H", "H") in rc:
        rc[("H", "H")] = max(rc[("H", "H")], HH_BOND)
    return rc


def bond_graph(atoms, rc):
    """Bonds (i, j, S): atom j in cell S is bonded to atom i in cell 0 (both directions)."""
    from ase.neighborlist import neighbor_list
    if len(atoms) < 2 and not any(atoms.pbc):
        return []
    sym = atoms.get_chemical_symbols()
    I, J, D, S = neighbor_list("ijdS", atoms, max(rc.values()), self_interaction=False)
    return [(int(i), int(j), tuple(int(x) for x in s)) for i, j, d, s in zip(I, J, D, S)
            if d <= rc[tuple(sorted((sym[i], sym[j])))]]


def components(n, bonds):
    """Groups of bonded atoms.  For each group: atom list, image offset of each atom
    (to make the group contiguous) and whether it is finite (no bond path that
    closes through a lattice translation)."""
    adj = [[] for _ in range(n)]
    for i, j, s in bonds:
        adj[i].append((j, s))
    off, comp, out = [None] * n, [None] * n, []
    for s0 in range(n):
        if comp[s0] is not None:
            continue
        cid = len(out)
        off[s0], comp[s0], stack, finite, members = (0, 0, 0), cid, [s0], True, [s0]
        while stack:
            i = stack.pop()
            for j, s in adj[i]:
                image = tuple(off[i][k] + s[k] for k in range(3))
                if comp[j] is None:
                    comp[j], off[j] = cid, image
                    stack.append(j)
                    members.append(j)
                elif image != off[j]:
                    finite = False               # la même paire revient par une autre maille : réseau étendu
        out.append({"atoms": sorted(members), "finite": finite})
    return out, off


def parse_fragments(spec, symbols, bonds):
    """Fragments as lists of 0-based atom indices, plus offsets for unwrapping."""
    n = len(symbols)
    comps, off = components(n, bonds)
    if spec.strip().lower() == "auto":
        # découpage chimique : on coupe les liaisons métal–non-métal (adsorbat | surface, ligands | métal)
        cut = [(i, j, s) for i, j, s in bonds if (symbols[i] in NONMETALS) == (symbols[j] in NONMETALS)]
        comps, off = components(n, cut)
        frags, singles = [], OrderedDict()
        for c in comps:
            if len(c["atoms"]) == 1:             # atomes isolés d'un même élément : un seul fragment
                singles.setdefault(symbols[c["atoms"][0]], []).extend(c["atoms"])
            else:
                frags.append(c["atoms"])
        frags += [sorted(v) for v in singles.values()]
        if len(frags) < 2:
            sys.exit("--fragments auto: the structure is a single group of bonded atoms; "
                     "give the fragments explicitly (e.g. --fragments '1-4;5-8' or 'C,O')")
    else:
        frags, used = [], set()
        for part in spec.split(";"):
            part = part.strip()
            if not part:
                continue
            idx = []
            for tok in part.split(","):
                tok = tok.strip()
                if re.fullmatch(r"\d+", tok):
                    idx.append(int(tok) - 1)
                elif re.fullmatch(r"\d+-\d+", tok):
                    a0, a1 = map(int, tok.split("-"))
                    idx += list(range(a0 - 1, a1))
                elif re.fullmatch(r"[A-Z][a-z]?", tok):
                    found = [i for i, s in enumerate(symbols) if s == tok]
                    if not found:
                        sys.exit(f"--fragments: no atom of element {tok}")
                    idx += found
                else:
                    sys.exit(f"--fragments: cannot read {tok!r} (atom numbers, ranges a-b or element symbols)")
            for i in idx:
                if not 0 <= i < n:
                    sys.exit(f"--fragments: atom {i + 1} does not exist ({n} atoms)")
                if i in used:
                    sys.exit(f"--fragments: atom {i + 1} is in two fragments")
                used.add(i)
            frags.append(sorted(set(idx)))
        rest = [i for i in range(n) if i not in used]
        if rest:
            frags.append(rest)
    # un fragment est fini si ses atomes n'appartiennent qu'à des groupes finis
    comp_of = {i: c for c in comps for i in c["atoms"]}
    finite = [all(comp_of[i]["finite"] for i in f) for f in frags]
    return frags, finite, off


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
    p.add_argument("--dim", choices=["auto", "0", "1", "2", "3"], default="auto",
                   help="periodicity: 3 crystal, 2 slab/layer, 1 chain, 0 molecule.  auto (default): "
                   "directions with a vacuum gap >= --vacuum are non-periodic; no cell -> 0.  "
                   "With --dim 1 or 2 the periodic directions are those with the smallest gaps")
    p.add_argument("--periodic", metavar="AXES",
                   help="periodic lattice directions, e.g. ab, c, abc, or none (overrides --dim)")
    p.add_argument("--vectors", metavar="'ax ay az[; bx by bz]'",
                   help="repetition vectors (A) of a chain (1 vector) or layer (2) given without a cell, e.g. an "
                   "XYZ file of one repeat unit; no vacuum needed.  Also read from the comment line of an XYZ "
                   "file: vectors=\"ax ay az; bx by bz\"")
    p.add_argument("--vacuum", type=float, default=6.0,
                   help="A, empty slab along a direction above which --dim auto makes it non-periodic")
    p.add_argument("--parms", default=DEFAULT_PARMS, help="eht_parms.dat to read valence electrons")
    p.add_argument("--params", help="custom eHT parameters for some elements, in eht_parms.dat format "
                   "(written into the bind input as a 'Parameters' section)")
    p.add_argument("--charge", type=float, default=0.0, help="charge of the cell")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--kmesh", type=int, nargs="+", metavar="N",
                   help="k mesh: 3 numbers (along a, b, c; non-periodic ones are set to 1) "
                   "or one per periodic direction")
    g.add_argument("--kspacing", type=float, default=0.30,
                   help="VASP-like KSPACING in 1/A (2 pi included), default 0.30; chains (1D) get at least "
                   f"{KMIN_LOWDIM[1]} points, layers (2D) {KMIN_LOWDIM[2]} per direction")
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
    p.add_argument("--fragments", metavar="SPEC",
                   help="fragment analysis (FMO): 'auto' = groups of bonded atoms, metal-nonmetal bonds "
                   "being cut (molecules, ligands, adsorbate | surface; isolated atoms of one element are "
                   "grouped), or groups separated by ';', each a comma "
                   "list of atom numbers (1-based, ranges a-b) and/or element symbols, e.g. '7-8' or 'C,O;Ni'. "
                   "Atoms not listed form one last fragment")
    p.add_argument("--fragment-charges", metavar="Q1,Q2,...",
                   help="charge of each fragment (default 0): electrons = valence electrons - charge")
    p.add_argument("--fmo-pdos-max", type=int, default=40,
                   help="DOS projected on each orbital of a fragment (FMO) for fragments with at most this "
                   "many orbitals (default 40; 0 = none)")
    p.add_argument("--extra", action="append", default=[],
                   help="raw text appended to the input (e.g. 'Nonweighted')")
    a = p.parse_args(argv)

    from ase.io import read
    from ase.data import covalent_radii, atomic_numbers

    atoms = read(a.structure, format=a.format)
    has_cell = abs(np.linalg.det(np.array(atoms.cell[:]))) > 1e-6
    try:
        vectors = parse_vectors(a.vectors) if a.vectors else (
            vectors_from_xyz(a.structure) if (a.format or "").startswith(("xyz", "extxyz"))
            or a.structure.lower().endswith(".xyz") else None)
    except ValueError as e:
        sys.exit(str(e))
    if vectors is not None:
        if has_cell:
            sys.exit("repetition vectors given but the file already has a cell (POSCAR, CIF): use one or the other")
        if a.periodic or a.dim not in ("auto", str(len(vectors))):
            sys.exit(f"{len(vectors)} repetition vector(s) means {len(vectors)}D: drop --dim/--periodic")
        atoms = with_repeat_vectors(atoms, vectors, max(20.0, 2 * a.vacuum))
        has_cell = True

    # ---- periodicity ---------------------------------------------------------
    gaps = starts = None
    if has_cell:
        gaps, starts = vacuum_gaps(np.array(atoms.cell[:]), atoms.get_scaled_positions(wrap=False))
    if vectors is not None:
        periodic, how = list(range(len(vectors))), "repetition vectors"
    elif a.periodic:
        txt = a.periodic.strip().lower()
        txt = "" if txt in ("none", "0", "-") else txt
        if any(c not in AXES for c in txt) or len(set(txt)) != len(txt):
            sys.exit(f"--periodic: letters among a, b, c (or 'none'), got {a.periodic!r}")
        periodic = [ax for ax in range(3) if AXES[ax] in txt]
        how = "--periodic"
    elif a.dim != "auto":
        nd = int(a.dim)
        if nd == 3 and not has_cell:
            sys.exit("--dim 3 needs a cell (POSCAR, CIF...)")
        if not has_cell:
            periodic = []
        else:
            # les directions les moins vides sont périodiques
            periodic = sorted(sorted(range(3), key=lambda ax: gaps[ax])[:nd])
        how = "--dim"
    elif not has_cell:
        periodic, how = [], "no cell in the file"
    elif not all(atoms.pbc):
        periodic, how = [ax for ax in range(3) if atoms.pbc[ax]], "pbc of the file"
    else:
        periodic = [ax for ax in range(3) if gaps[ax] < a.vacuum]
        how = f"vacuum >= {a.vacuum:g} A"
    if not has_cell and periodic:
        sys.exit("periodic directions given but the file has no cell")
    dim = len(periodic)
    nonper = [ax for ax in range(3) if ax not in periodic]
    if a.primitive:
        if dim < 3:
            sys.exit("--primitive is only for 3D crystals")
        atoms = to_primitive(atoms, a.symprec)
    if has_cell and nonper:
        # dérouler la structure le long des directions non périodiques : le feuillet, la chaîne ou la
        # molécule ne doit pas être coupé par le bord de la maille (atomes ramenés au-dessus du vide)
        frac = atoms.get_scaled_positions(wrap=False)
        for ax in nonper:
            frac[:, ax] = (frac[:, ax] - starts[ax] + 1e-9) % 1.0 + starts[ax] - 1e-9
        atoms.set_scaled_positions(frac)
        for ax in nonper:
            if gaps[ax] < 4.0:
                print(f"warning: direction {AXES[ax]} treated as non-periodic but the largest empty slab "
                      f"along it is only {gaps[ax]:.2f} A: the structure is cut there", file=sys.stderr)
    for ax in periodic:
        if gaps is not None and gaps[ax] >= a.vacuum:
            print(f"warning: direction {AXES[ax]} is periodic but has a {gaps[ax]:.1f} A vacuum gap "
                  f"(--dim auto would make it non-periodic)", file=sys.stderr)
    atoms.pbc = [ax in periodic for ax in range(3)]
    cell = np.array(atoms.cell[:]) if has_cell else np.zeros((3, 3))
    pvecs = cell[periodic]                                   # vecteurs de réseau de bind, dans l'ordre
    bvecs = sub_reciprocal(pvecs) if dim else np.zeros((0, 3))
    print(f"periodicity: {dim}D ({''.join(AXES[ax] for ax in periodic) or 'none'} periodic; {how})"
          + ("" if gaps is None else "  [largest empty slab along a, b, c: "
             + ", ".join(f"{g:.1f}" for g in gaps) + " A]"))
    symbols = atoms.get_chemical_symbols()
    rc = pair_cutoffs(symbols, a.rcut, a.bond_scale)

    # ---- fragments (FMO) ------------------------------------------------------
    frags = []
    if a.fragments:
        flist, ffinite, off = parse_fragments(a.fragments, symbols, bond_graph(atoms, rc))
        # fragments finis (molécules, ligands) rendus d'un seul tenant : bind calcule leurs orbitales
        # comme celles d'une molécule isolée, avec les positions de la maille ; un fragment coupé par le
        # bord de la maille serait faux. On déplace ses atomes d'un vecteur de réseau (cristal inchangé).
        if dim:
            P = atoms.get_positions()
            for f, fin in zip(flist, ffinite):
                if fin:
                    for i in f:
                        P[i] = P[i] + np.array(off[i]) @ cell
            atoms.set_positions(P)
        charges = [0.0] * len(flist)
        if a.fragment_charges:
            q = [float(x) for x in a.fragment_charges.split(",")]
            if len(q) > len(flist):
                sys.exit(f"--fragment-charges: {len(q)} values for {len(flist)} fragments")
            charges[:len(q)] = q
        for f, fin, q in zip(flist, ffinite, charges):
            frags.append({"atoms": f, "finite": fin, "charge": q})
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
    if dim:
        w(f"; atoms 1..N are the crystal, the last {dim} are dummies (&) = ends of "
          + ", ".join(AXES[ax] for ax in periodic))
        w(f"; {dim}D: periodic along " + ", ".join(AXES[ax] for ax in periodic))
    else:
        w("; 0D: molecule / cluster (no lattice)")
        w("")
        w("Molecular")
    w("")
    w("Geometry")
    w(f"{nat + dim}")
    starred = []                                     # éléments à paramètres propres, dans l'ordre
    for i, (s, r) in enumerate(zip(symbols, pos), 1):
        lab = s
        if s.upper() in custom and s.upper() not in starred:
            starred.append(s.upper())
            lab = "*"                                # 1re occurrence : paramètres lus dans « Parameters »
        w(f"{i:4d} {lab:2s} {r[0]:16.10f} {r[1]:16.10f} {r[2]:16.10f}")
    for k, ax in enumerate(periodic):
        r = pos[0] + cell[ax]
        w(f"{nat + 1 + k:4d} &  {r[0]:16.10f} {r[1]:16.10f} {r[2]:16.10f}")
    w("")
    if starred:
        w(f"; paramètres eHT propres, lus dans {os.path.basename(a.params)} (les autres : eht_parms.dat)")
        w("; Sym Z Nval  ns zeta_s IP_s  np zeta_p IP_p  [nd zeta1 IP_d c1 zeta2 c2]")
        w("Parameters")
        for sym in starred:
            w(custom[sym]["line"])
        w("")
    ovl = overlaps_for(bvecs, a.rcut_overlap)
    if dim:
        w("Lattice")
        w(f"{dim}")
        w(" ".join(map(str, ovl + [0] * (3 - dim))))
        for k in range(dim):
            w(f"1 {nat + 1 + k}")
        w("")
    w("Electrons")
    w(f"{nelect:g}")
    if frags:
        off_orb = 0
        for fr in frags:
            fr["electrons"] = sum(parms[symbols[i].upper()]["nval"] for i in fr["atoms"]) - fr["charge"]
            fr["norb"] = sum(1 for (ia, s, l) in orbs if ia in fr["atoms"])
            fr["fmo_offset"] = off_orb               # orbitales de fragment numérotées à la suite (bind)
            off_orb += fr["norb"]
            fr["formula"] = Atoms_formula([symbols[i] for i in fr["atoms"]])
        if abs(sum(fr["electrons"] for fr in frags) - nelect) > 1e-6:
            print(f"warning: fragments hold {sum(fr['electrons'] for fr in frags):g} electrons, the cell "
                  f"{nelect:g} (check --fragment-charges)", file=sys.stderr)
        w("")
        w("; orbitales de fragments (FMO) : fragment, formule, atomes ; numérotation des orbitales de fragment à la suite")
        for k, fr in enumerate(frags, 1):
            w(f"; ehtview-fragment {k} {fr['formula']} {'finite' if fr['finite'] else 'extended'} "
              f"norb {fr['norb']} electrons {fr['electrons']:g} charge {fr['charge']:g}")
        w("FMO")
        w(f"{len(frags)}")
        w(", ".join(f"{fr['electrons']:g}" for fr in frags))
        for fr in frags:
            w(int_ranges([i + 1 for i in fr["atoms"]]))
    w("")

    # ---- k points ----------------------------------------------------------
    # mesh : une valeur par direction périodique, dans l'ordre des vecteurs de bind
    if a.kmesh:
        if len(a.kmesh) == 3:
            mesh = [a.kmesh[ax] for ax in periodic]
            if any(a.kmesh[ax] != 1 for ax in nonper):
                print("warning: --kmesh values along non-periodic directions ignored", file=sys.stderr)
        elif len(a.kmesh) == dim:
            mesh = list(a.kmesh)
        else:
            sys.exit(f"--kmesh: give 3 numbers or {dim} (one per periodic direction)")
    else:
        mesh = kmesh_from_spacing(bvecs, a.kspacing)
    kpts = time_reversal_mesh(mesh + [1] * (3 - dim), gamma_centred=not a.mp_shift) if dim else []
    w("Average Properties")
    w("")
    if dim:
        w(f"; {'MP' if a.mp_shift else 'Gamma-centred'} mesh {'x'.join(map(str, mesh))} along "
          f"{', '.join(AXES[ax] for ax in periodic)}, reduced by time reversal only")
        w("K Points")
        w(f"{len(kpts)}")
        for k, wt in kpts:
            w(f"{k[0]: .10f} {k[1]: .10f} {k[2]: .10f} {wt}")
        w("")

    # ---- band path -----------------------------------------------------------
    band = None
    if not a.no_band and dim:
        # chemin d'ASE sur une maille où les vecteurs non périodiques sont remplacés par des vecteurs
        # unitaires perpendiculaires aux directions périodiques : ASE reconnaît alors le réseau 2D ou
        # 1D (un vecteur hors plan oblique le lui fait manquer) ; les coordonnées réduites des points
        # spéciaux le long des directions périodiques ne changent pas.
        from ase.cell import Cell
        pcell = cell.copy()
        if dim < 3:
            null = np.linalg.svd(pvecs)[2][dim:]            # base orthonormée du complément
            for ax, v in zip(nonper, null):
                pcell[ax] = 10.0 * v
            if np.linalg.det(pcell) < 0:
                pcell[nonper[-1]] *= -1
        pc = Cell(pcell)
        pbc = [ax in periodic for ax in range(3)]
        bp = pc.bandpath(path=a.path, npoints=0, pbc=pbc) if a.path else pc.bandpath(npoints=0, pbc=pbc)
        sp = {lab: np.asarray(k)[periodic].tolist() + [0.0] * (3 - dim)   # ordre des vecteurs de bind
              for lab, k in bp.special_points.items()}
        pts, jump_after = [], []
        from ase.dft.kpoints import parse_path_string
        for labels in parse_path_string(bp.path):
            if pts:
                jump_after.append(len(pts) - 1)   # segment pts[-1] -> next is a jump
            pts += [(lab, [float(x) for x in sp[lab]]) for lab in labels]
        w("Band")
        if jump_after:
            # lu par yargla-eht : segments (numérotés à partir de 0) qui sont des sauts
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
    projections = []
    if a.pdos != "none":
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
    # DOS projetée sur chaque orbitale de fragment (fragments de taille raisonnable)
    for k, fr in enumerate(frags, 1):
        # fragment étendu : bind calcule ses « orbitales de fragment » sur les seuls atomes de la maille
        # (un amas, sans sens physique) ; on ne projette que sur les fragments finis
        fr["pdos"] = fr["finite"] and 0 < fr["norb"] <= a.fmo_pdos_max
        if fr["pdos"]:
            for m in range(fr["norb"]):
                projections.append(("FMO", [fr["fmo_offset"] + m + 1], f"F{k}.{m + 1}"))
    if projections:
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
        shells = bond_shells(atoms, rc, a.shell_tol, a.max_per_shell)[: a.max_shells]
        if shells:
            kinds = ["Atom"] + (["H-Atom"] if a.cohp else [])
            lines, which = [], 0
            for kind in kinds:
                for sh in shells:
                    which += 1
                    for (i, j, s3, d) in sh["bonds"]:
                        s = [s3[ax] for ax in periodic] + [0] * (3 - dim)   # mailles dans l'ordre de bind
                        i, j, s = bind_canonical_bond(i, j, s)
                        lines.append(f"{kind:6s} {which:3d} {i + 1:4d} {j + 1:4d}  {s[0]:2d} {s[1]:2d} {s[2]:2d}"
                                     f"   ; d = {d:.4f}")
                    coop_meta.append({"which": which,
                                      "quantity": "COOP" if kind == "Atom" else "HP",
                                      "pair": "-".join(sh["pair"]),
                                      "d": round(sh["d"], 4), "nbonds": len(sh["bonds"]),
                                      "label": f"{'COOP' if kind == 'Atom' else 'HP'} "
                                               f"{'-'.join(sh['pair'])} {sh['d']:.3f}"})
            w("COOP")
            w(f"; type which atom1 atom2  cell({' '.join(AXES[ax] for ax in periodic) or '-'}) "
              f"-- {len(shells)} shell(s)")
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
    if dim:
        w("levels")                     # énergies à chaque point k : DOS et COOP par la méthode des tétraèdres (yargla-eht)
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
        "dim": dim,
        "periodic_axes": "".join(AXES[ax] for ax in periodic),
        "cell": cell.tolist(),
        "lattice_vectors": pvecs.tolist(),
        # lignes = b_i (2 pi compris) des vecteurs de bind, complétées par des zéros : k_cart = k_red . rec
        "reciprocal_cell_2pi": (2 * np.pi * np.vstack([bvecs, np.zeros((3 - dim, 3))])).tolist(),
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
        "fragments": [{"atoms": [i + 1 for i in fr["atoms"]], "formula": fr["formula"],
                       "finite": fr["finite"], "charge": fr["charge"], "electrons": fr["electrons"],
                       "norb": fr["norb"], "fmo_offset": fr["fmo_offset"], "pdos_per_fmo": fr["pdos"]}
                      for fr in frags],
    }
    with open(out + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    print(f"wrote {out}  ({dim}D, {nat} atoms, {len(orbs)} orbitals, {nelect:g} e-, "
          f"mesh {mesh} -> {len(kpts)} k, {len(pdos_meta)} PDOS, {len(coop_meta)} COOP/HP curves)")
    print(f"wrote {out}.meta.json")


if __name__ == "__main__":
    main()

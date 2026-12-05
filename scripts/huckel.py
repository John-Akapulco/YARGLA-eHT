#!/usr/bin/env python3
"""Hückel simple (HMO) : descripteurs énergétiques, électroniques, de réactivité et topologiques d'un système π.

Version de référence, en Python, du calcul « Hückel simple » de la page /huckel (share/eht_huckel.html) : mêmes
paramètres (Streitwieser 1961), mêmes conventions, mêmes résultats (tests/test_huckel.py le vérifie sur les 51
molécules du TP). Seule dépendance obligatoire : numpy ; matplotlib pour --plot, RDKit pour l'entrée SMILES.

Conventions
  H = α·1 + β·A ; A[i,i] = h_i (α_i = α + h_i β), A[i,j] = k_ij si i–j liés, 0 sinon ; α = 0, |β| = 1, β < 0.
  ε_i = α + x_i β, x_i valeur propre de A ; OM classées par x décroissant (x > 0 : liante).
  Z_μ : électrons π apportés par l'atome μ (C 1, N pyridinique 1, N pyrrolique 2, O carbonyle 1, O éther 2…).
  Niveaux dégénérés partiellement remplis : électrons répartis également sur le niveau, ce qui revient à moyenner
  les densités sur le sous-espace dégénéré (résultat indépendant de la base choisie par la diagonalisation).
  Indices d'atomes : à partir de 0 dans l'API Python, à partir de 1 dans les fichiers JSON et les tableaux.

Utilisation
  python huckel.py molecule.json --out results.json --csv prefixe --plot
  python huckel.py examples/09_huckel/molecules.json --key benzene          (catalogue de la page /huckel)
  python huckel.py --smiles "c1ccncc1"                                        (RDKit requis)

  from huckel import run_huckel
  r = run_huckel({"atoms": ["C"] * 6, "bonds": [[1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 1]]})
  print(r.table())

Limites : modèle π seul ; recouvrement et répulsion électronique négligés ; les valeurs absolues dépendent des
paramètres h et k, seules les tendances relatives sont fiables (voir README, « Hückel simple : descripteurs »).
"""
from __future__ import annotations

import argparse
import copy
import csv
import json
import math
import sys
from dataclasses import dataclass, field, asdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------------------------------- paramètres
# Streitwieser (1961), tableau du polycopié de TP de L3 PC ; identiques au tableau ELEM de share/eht_huckel.html.
# Z : électrons π apportés ; h : α_X = α + h β ; k : β_CX = k β ; entre deux hétéroatomes k_XY = k_CX·k_CY.
DEFAULT_PARAMS = {
    "atoms": {
        "C":  {"symbol": "C",  "Z": 1, "h": 0.0,  "k": 1.0, "label": "C"},
        "N":  {"symbol": "N",  "Z": 1, "h": 0.5,  "k": 1.0, "label": "N pyridinique, imine"},
        "N:": {"symbol": "N",  "Z": 2, "h": 1.5,  "k": 0.8, "label": "N pyrrolique, amine"},
        "O":  {"symbol": "O",  "Z": 1, "h": 1.0,  "k": 1.0, "label": "O carbonyle"},
        "O:": {"symbol": "O",  "Z": 2, "h": 2.0,  "k": 0.8, "label": "O furanique, éther, phénol"},
        "O-": {"symbol": "O",  "Z": 2, "h": 0.75, "k": 0.8, "label": "O⁻ énolate, phénolate"},
        "S":  {"symbol": "S",  "Z": 1, "h": 0.4,  "k": 1.0, "label": "S thiocarbonyle"},
        "S:": {"symbol": "S",  "Z": 2, "h": 1.3,  "k": 0.6, "label": "S thiophénique, thioéther"},
        "F":  {"symbol": "F",  "Z": 2, "h": 3.0,  "k": 0.7, "label": "F"},
        "Cl": {"symbol": "Cl", "Z": 2, "h": 2.0,  "k": 0.4, "label": "Cl"},
        "B":  {"symbol": "B",  "Z": 0, "h": -1.0, "k": 0.7, "label": "B (orbitale vacante)"},
    },
    "beta_eV": -2.7,          # β « spectroscopique » (eV) : conversion de l'écart en énergie et en longueur d'onde
    "alpha_eV": None,         # α (eV) : nécessaire pour IP, EA, χ, μ, ω en valeur absolue ; sinon donnés en α + xβ
    "mcconnell_Q_mT": -2.3,   # constante de McConnell (mT) : a_H = Q ρ_C
    "degeneracy_tol": 1e-6,   # deux x plus proches que cela sont dégénérés
    "gap_threshold": 1e-3,    # couche fermée : écart HO–BV supérieur à ce seuil (unités |β|)
    "nucleophilicity_ref_x": 1.0,   # x_HO de la référence de nucléophilie (éthylène, x = 1)
}
# énergies de liaison de Hess et Schaad (J. Am. Chem. Soc. 1971, 93, 305), unités β, hydrocarbures :
# type de liaison (nombre de H sur chaque carbone) → énergie
HESS_SCHAAD = {("=", 2, 1): 2.0000, ("=", 2, 0): 2.0000, ("=", 1, 1): 2.0699, ("=", 1, 0): 2.1083, ("=", 0, 0): 2.1716,
               ("-", 1, 1): 0.4660, ("-", 1, 0): 0.4362, ("-", 0, 0): 0.4358}
EV_NM = 1239.841984       # λ (nm) = 1239,84 / E (eV)
E_ANG_DEBYE = 4.80320     # 1 e·Å = 4,8032 D


# ---------------------------------------------------------------------------------------------------- molécule
@dataclass
class Atom:
    symbol: str                       # élément (C, N, O…)
    type: str | None = None           # clé du tableau de paramètres (C, N, N:, O, O:, O-…)
    h: float = 0.0
    Z: int = 1
    k: float = 1.0                    # k_CX par défaut de l'atome (liaisons sans k explicite)
    xyz: tuple | None = None          # coordonnées (Å), facultatives (moment dipolaire, dessin)


@dataclass
class Molecule:
    atoms: list
    bonds: list                       # (i, j, k) indices à partir de 0
    charge: int = 0
    name: str = ""

    @property
    def n(self):
        return len(self.atoms)


def _atom_from(spec, P):
    """Atome depuis une chaîne (« C », « N: ») ou un dictionnaire {symbol|type, h, Z, k, x, y, z|xyz}."""
    table = P["atoms"]
    if isinstance(spec, str):
        spec = {"type": spec}
    t = spec.get("type")
    if t is None and spec.get("symbol") in table:
        t = spec["symbol"]
    base = dict(table.get(t, {})) if t else {}
    sym = spec.get("symbol") or base.get("symbol") or (t.rstrip(":-") if t else "C")
    xyz = spec.get("xyz")
    if xyz is None and "x" in spec and "y" in spec:
        xyz = (spec["x"], spec["y"], spec.get("z", 0.0))
    if not base and not {"h", "Z"} <= set(spec):
        raise ValueError(f"atome {spec!r} : type inconnu ({', '.join(table)}) et h, Z non donnés")
    return Atom(symbol=sym, type=t, h=float(spec.get("h", base.get("h", 0.0))), Z=int(spec.get("Z", base.get("Z", 1))),
                k=float(spec.get("k", base.get("k", 1.0))), xyz=tuple(map(float, xyz)) if xyz is not None else None)


def bond_k(a: Atom, b: Atom) -> float:
    """k_ij par défaut : k_CX entre C et X, k_CX·k_CY entre deux hétéroatomes (comme la page /huckel)."""
    if a.symbol == "C":
        return b.k
    if b.symbol == "C":
        return a.k
    return a.k * b.k


def molecule_from_dict(d: dict, params=None) -> Molecule:
    """Molécule depuis un dictionnaire JSON.

    Format décrit dans le README : {"name", "atoms": [...], "bonds": [[i, j] ou [i, j, k]], "charge", "n_pi"} avec des
    indices à partir de 1 ; accepte aussi le format du catalogue de la page /huckel ({"atomes": [{"x", "y", "type"}],
    "liaisons": [[i, j]], "charge", "title"}) et {"smiles": "..."}."""
    P = merge_params(params)
    if "smiles" in d and not d.get("atoms"):
        mol = molecule_from_smiles(d["smiles"], P)
        if "charge" in d:
            mol.charge = int(d["charge"])
        return mol
    atoms = [_atom_from(a, P) for a in d.get("atoms", d.get("atomes", []))]
    if not atoms:
        raise ValueError("aucun atome")
    bonds, seen = [], set()
    for b in d.get("bonds", d.get("liaisons", [])):
        i, j = int(b[0]) - 1, int(b[1]) - 1
        if not (0 <= i < len(atoms) and 0 <= j < len(atoms)) or i == j:
            raise ValueError(f"liaison {b} : indices hors de 1…{len(atoms)}")
        key = (min(i, j), max(i, j))
        if key in seen:
            continue
        seen.add(key)
        bonds.append((i, j, float(b[2]) if len(b) > 2 and b[2] is not None else bond_k(atoms[i], atoms[j])))
    return Molecule(atoms=atoms, bonds=bonds, charge=int(d.get("charge", 0)),
                    name=d.get("name") or d.get("titre") or d.get("title") or "")


def molecule_from_smiles(smiles: str, params=None) -> Molecule:
    """Système π conjugué d'un SMILES (RDKit) : atomes sp² / aromatiques, plus les atomes à doublet (N, O, S, F, Cl)
    liés à un atome conjugué ; types assignés comme dans la page /huckel. Les liaisons simples entre deux atomes
    du système conjugué sont incluses (conjugaison), le reste (σ) est ignoré."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as e:      # repli : description manuelle (JSON)
        raise RuntimeError("entrée SMILES : RDKit est requis (pip install rdkit) ; sinon décrire la molécule en JSON") from e
    P = merge_params(params)
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"SMILES illisible : {smiles}")
    AllChem.Compute2DCoords(m)
    conf = m.GetConformer()

    def unsat(a):                 # atome d'une liaison multiple ou aromatique, carbocation, carbanion, radical, B trivalent
        s = a.GetSymbol()
        if a.GetIsAromatic() or any(b.GetBondTypeAsDouble() > 1.0 for b in a.GetBonds()):
            return True
        if s == "C" and (a.GetFormalCharge() != 0 or a.GetNumRadicalElectrons() > 0):
            return True
        return s == "B" and a.GetDegree() + a.GetTotalNumHs() == 3

    core = {a.GetIdx() for a in m.GetAtoms() if unsat(a)}
    pi = set(core)
    for a in m.GetAtoms():        # doublets libres conjugués : N, O, S, F, Cl portés par un atome du cœur
        if a.GetIdx() not in core and a.GetSymbol() in ("N", "O", "S", "F", "Cl") and \
                any(nb.GetIdx() in core for nb in a.GetNeighbors()):
            pi.add(a.GetIdx())
    if not pi:
        raise ValueError(f"{smiles} : aucun système π conjugué")
    order = sorted(pi)
    loc = {g: i for i, g in enumerate(order)}
    atoms = []
    # charge du système π : celle des carbones chargés (carbocation : 0 e⁻ π, carbanion : 2 e⁻ π). Les charges
    # formelles des hétéroatomes sont déjà dans leur type : O⁻ (2 e⁻), pyridinium et iminium N⁺ (1 e⁻).
    charge = 0
    for g in order:
        a = m.GetAtomWithIdx(g)
        s, q, aro = a.GetSymbol(), a.GetFormalCharge(), a.GetIsAromatic()
        dbl = any(b.GetBondTypeAsDouble() == 2.0 for b in a.GetBonds() if b.GetOtherAtomIdx(g) in pi)
        if s == "C":
            t = "C"
            charge += q
        elif s in ("B", "F", "Cl"):
            t = s
        elif s == "O":
            t = "O-" if q < 0 else ("O" if dbl or (aro and q > 0) else "O:")
        elif s == "S":
            t = "S" if dbl else "S:"
        elif s == "N":
            if q > 0 and (aro or dbl):
                t = "N"                       # pyridinium, iminium
            elif dbl or (aro and a.GetTotalNumHs() == 0 and a.GetDegree() == 2):
                t = "N"                       # pyridine, imine
            else:
                t = "N:"                      # pyrrole, amine, aniline
        else:
            raise ValueError(f"{smiles} : élément {s} non paramétré")
        p = conf.GetAtomPosition(g)
        base = P["atoms"][t]
        atoms.append(Atom(symbol=base["symbol"], type=t, h=base["h"], Z=base["Z"], k=base["k"], xyz=(p.x, p.y, 0.0)))
    bonds = []
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in pi and j in pi:
            bonds.append((loc[i], loc[j], bond_k(atoms[loc[i]], atoms[loc[j]])))
    return Molecule(atoms=atoms, bonds=bonds, charge=charge, name=smiles)


def merge_params(params=None) -> dict:
    """Paramètres par défaut complétés ou remplacés par ceux donnés (dictionnaire éditable, même structure)."""
    P = copy.deepcopy(DEFAULT_PARAMS)
    for key, val in (params or {}).items():
        if key == "atoms":
            for t, d in val.items():
                P["atoms"].setdefault(t, {"symbol": t.rstrip(":-"), "Z": 1, "h": 0.0, "k": 1.0}).update(d)
        else:
            P[key] = val
    return P


# ---------------------------------------------------------------------------------------------------- graphe
def _adjacency(n, bonds):
    nb = [set() for _ in range(n)]
    for i, j, *_ in bonds:
        nb[i].add(j)
        nb[j].add(i)
    return nb


def _components(nb):
    seen, comps = set(), []
    for s in range(len(nb)):
        if s in seen:
            continue
        st, comp = [s], []
        seen.add(s)
        while st:
            v = st.pop()
            comp.append(v)
            for w in nb[v] - seen:
                seen.add(w)
                st.append(w)
        comps.append(sorted(comp))
    return comps


def count_matchings(n, bonds, perfect: bool, limit_atoms: int = 64) -> int | None:
    """Nombre de couplages du graphe : parfaits (structures de Kekulé) ou tous, ensemble vide compris (indice de
    Hosoya Z). Récurrence sur le plus petit sommet libre, mémorisée sur l'ensemble des sommets restants."""
    if n > limit_atoms:
        return None
    nb = _adjacency(n, bonds)
    memo = {}

    def rec(mask):
        if mask == 0:
            return 1
        if mask in memo:
            return memo[mask]
        v = (mask & -mask).bit_length() - 1
        rest = mask & ~(1 << v)
        tot = 0 if perfect else rec(rest)            # v laissé libre (Hosoya seulement)
        for w in nb[v]:
            if rest >> w & 1:
                tot += rec(rest & ~(1 << w))
        memo[mask] = tot
        return tot

    return rec((1 << n) - 1)


def kekule_structures(n, bonds, cap=2000):
    """Couplages parfaits (listes de liaisons doubles), au plus cap."""
    nb = _adjacency(n, bonds)
    out = []

    def rec(free, cur):
        if len(out) >= cap:
            return
        if not free:
            out.append(list(cur))
            return
        v = min(free)
        for w in sorted(nb[v]):
            if w in free:
                rec(free - {v, w}, cur + [(v, w)])

    rec(frozenset(range(n)), [])
    return out


def char_poly(A) -> list:
    """Coefficients de det(x·1 − A), du degré n au degré 0 (Faddeev–LeVerrier en fractions : entiers exacts pour
    une matrice d'adjacence binaire)."""
    n = len(A)
    F = [[Fraction(float(A[i][j])).limit_denominator(10000) for j in range(n)] for i in range(n)]
    coef = [Fraction(1)]
    Mk = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        # M_k = A·M_{k−1} + c_{n−k+1}·1
        prev = Mk
        Mk = [[sum(F[i][l] * prev[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        for i in range(n):
            Mk[i][i] += coef[-1]
        AM = [[sum(F[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        coef.append(-sum(AM[i][i] for i in range(n)) / k)
    return [int(c) if c.denominator == 1 else float(c) for c in coef]


# ---------------------------------------------------------------------------------------------------- résultat
@dataclass
class HuckelResult:
    name: str
    n: int
    n_pi: int
    charge: int
    atoms: list                      # étiquettes (C1, N2…)
    types: list
    bonds: list                      # [(i, j, k)] indices à partir de 0
    # 1. énergies
    orbital_energies: list           # x_i (ε_i = α + x_i β), décroissants
    occupations: list
    homo: int | None                 # indice de l'OM (dernière du niveau HO), à partir de 0
    lumo: int | None
    somo: list                       # OM à moitié occupées
    E_pi: float                      # E_π = N_π α + E_pi β
    E_ref: float | None
    DE: float | None
    DE_per_electron: float | None
    REPE: float | None
    gap: float | None                # (x_HO − x_BV)|β|, unités |β|
    gap_eV: float | None
    lambda_nm: float | None
    IP: float | None                 # IP = −α − x_HO β : coefficient de |β| (IP = −α + IP·|β|) ; eV si alpha_eV
    EA: float | None
    # 2. populations
    C: list                          # C[μ][i]
    P: list
    q: list                          # densité π q_μ = P_μμ
    Q: list                          # charge nette π Z_μ − q_μ
    p: list                          # ordre de liaison π par liaison
    total_bond_order: list
    free_valence: list
    dipole_pi: dict | None
    # 3. réactivité locale
    f_minus: list | None
    f_plus: list | None
    f_zero: list | None
    dual: list | None
    S_E: list
    S_N: list
    S_R: list
    L_plus: list
    L_minus: list
    L_rad: list
    pol_aa: list | None
    pol_self: list | None
    pol_bond: list | None
    # 4. réactivité globale
    global_reactivity: dict
    # 5. radicaux
    spin_density: list
    multiplicity: int
    hyperfine_McConnell: list
    # 6. aromaticité et topologie
    aromaticity_rule: dict
    closed_shell: bool
    degeneracies: list
    char_poly: list
    n_kekule: int | None
    hosoya_index: int | None
    randic_index: float
    graph_energy: float
    checks: dict
    params: dict = field(repr=False, default_factory=dict)
    notes: list = field(default_factory=list)

    # ----------------------------------------------------------------- exports
    def to_dict(self) -> dict:
        d = asdict(self)
        d["bonds"] = [[i + 1, j + 1, k] for i, j, k in self.bonds]
        for key in ("homo", "lumo"):
            d[key] = None if d[key] is None else d[key] + 1
        d["somo"] = [i + 1 for i in self.somo]
        d["index_base"] = 1
        return _clean(d)

    def to_json(self, path=None, indent=1) -> str:
        s = json.dumps(self.to_dict(), ensure_ascii=False, indent=indent)
        if path:
            Path(path).write_text(s + "\n", encoding="utf-8")
        return s

    def atom_rows(self):
        cols = ["atome", "q", "Q", "F", "f-", "f+", "f0", "Δf", "S_E", "S_N", "π_μμ", "L+", "L-", "L·", "ρ_spin"]
        rows = []
        for m in range(self.n):
            g = lambda v: None if v is None else v[m]
            rows.append([self.atoms[m], self.q[m], self.Q[m], self.free_valence[m], g(self.f_minus), g(self.f_plus),
                         g(self.f_zero), g(self.dual), self.S_E[m], self.S_N[m], g(self.pol_self),
                         self.L_plus[m], self.L_minus[m], self.L_rad[m], self.spin_density[m]])
        return cols, rows

    def bond_rows(self):
        cols = ["liaison", "k", "p", "ordre total", "π_liaison"]
        rows = []
        for b, (i, j, k) in enumerate(self.bonds):
            rows.append([f"{self.atoms[i]}–{self.atoms[j]}", k, self.p[b], self.total_bond_order[b],
                         None if self.pol_bond is None else self.pol_bond[b][b]])
        return cols, rows

    def to_csv(self, prefix):
        """Deux fichiers : <prefixe>_atomes.csv et <prefixe>_liaisons.csv."""
        out = []
        for suffix, (cols, rows) in (("atomes", self.atom_rows()), ("liaisons", self.bond_rows())):
            f = Path(f"{prefix}_{suffix}.csv")
            with f.open("w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(cols)
                for r in rows:
                    w.writerow(["" if v is None else (f"{v:.6f}" if isinstance(v, float) else v) for v in r])
            out.append(f)
        return out

    def table(self) -> str:
        """Tableaux lisibles : niveaux, atomes, liaisons, descripteurs globaux."""
        L = []
        L.append(f"{self.name or 'molécule'} : {self.n} centres, {self.n_pi} électrons π, charge {self.charge:+d}")
        L.append("\nOM   x (ε = α + xβ)   n")
        for i, (x, o) in enumerate(zip(self.orbital_energies, self.occupations)):
            tag = " HO" if i == self.homo else ""
            tag += " BV" if i == self.lumo else ""
            tag += " SO" if i in self.somo else ""
            L.append(f"{i + 1:>3}   {x:>+9.4f}        {o:.2f}{tag}")
        cols, rows = self.atom_rows()
        L.append("\n" + _fmt_table(cols, rows))
        cols, rows = self.bond_rows()
        L.append("\n" + _fmt_table(cols, rows))
        L.append("\nDescripteurs globaux")
        g = self.global_summary()
        w = max(map(len, g))
        for k, v in g.items():
            L.append(f"  {k:<{w}}  {v}")
        if self.notes:
            L.append("\nRemarques")
            L.extend(f"  - {s}" for s in self.notes)
        bad = [k for k, v in self.checks.items() if isinstance(v, dict) and v.get("ok") is False]
        L.append("\nVérifications internes : " + ("toutes satisfaites" if not bad else "ÉCHEC " + ", ".join(bad)))
        return "\n".join(L)

    def global_summary(self) -> dict:
        f = lambda v, n=4: "—" if v is None else (f"{0.0 if abs(v) < 0.5 * 10 ** -n else v:.{n}f}" if isinstance(v, float) else str(v))
        G = self.global_reactivity
        unit = "eV" if G.get("in_eV") else "unités |β| (α non donné : valeurs relatives à α)"
        return {
            "E_π": f"{self.n_pi}α + {self.E_pi:.4f}β",
            "E_π(référence localisée)": "—" if self.E_ref is None else f"{self.n_pi}α + {self.E_ref:.4f}β",
            "DE (délocalisation)": f(self.DE) + (" |β|" if self.DE is not None else ""),
            "DE par électron π": f(self.DE_per_electron),
            "REPE (Hess–Schaad)": f(self.REPE),
            "écart HO–BV": f"{f(self.gap)} |β|" + (f" = {self.gap_eV:.2f} eV, λ ≈ {self.lambda_nm:.0f} nm" if self.lambda_nm else ""),
            "IP (Koopmans)": f(G.get("IP")) + (" eV" if G.get("in_eV") else " (−α + IP|β|)"),
            "EA (Koopmans)": f(G.get("EA")) + (" eV" if G.get("in_eV") else " (−α + EA|β|)"),
            "χ électronégativité": f(G.get("chi")) + ("" if G.get("in_eV") else " (−α + χ|β|)"),
            "μ potentiel chimique": f(G.get("mu")) + ("" if G.get("in_eV") else " (α + μ|β|)"),
            "η dureté": f(G.get("eta")) + (" eV" if G.get("in_eV") else " |β|"),
            "S mollesse = 1/(2η)": f(G.get("S")),
            "ω électrophilie": f(G.get("omega")) if G.get("omega") is not None else "— (donner alpha_eV)",
            "nucléophilie (x_HO − x_réf)": f(G.get("nucleophilicity")),
            "unités globales": unit,
            "multiplicité": str(self.multiplicity),
            "couche fermée": "oui" if self.closed_shell else "non",
            "règle de Hückel": self.aromaticity_rule.get("verdict", "—"),
            "dégénérescences": ", ".join(f"{x:+.4f}×{g}" for x, g in self.degeneracies if g > 1) or "aucune",
            "polynôme caractéristique": _poly_str(self.char_poly),
            "structures de Kekulé": f(self.n_kekule),
            "indice de Hosoya Z": f(self.hosoya_index),
            "indice de Randić": f(self.randic_index),
            "énergie de graphe": f(self.graph_energy),
        }


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return None if not math.isfinite(v) else round(v, 10)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _fmt_table(cols, rows):
    f3 = lambda v: f"{0.0 if abs(v) < 5e-4 else v:.3f}"
    s = [[c for c in cols]] + [["—" if v is None else (f3(v) if isinstance(v, float) else str(v)) for v in r] for r in rows]
    w = [max(len(r[c]) for r in s) for c in range(len(cols))]
    return "\n".join("  ".join(v.rjust(w[c]) if c else v.ljust(w[c]) for c, v in enumerate(r)) for r in s)


def _poly_str(c):
    n = len(c) - 1
    terms = []
    for d, a in enumerate(c):
        if abs(a) < 1e-12:
            continue
        p = n - d
        a_s = f"{abs(a):g}" if (abs(a) != 1 or p == 0) else ""
        x_s = "" if p == 0 else ("x" if p == 1 else f"x^{p}")
        terms.append(("− " if a < 0 else "+ ") + a_s + x_s)
    s = " ".join(terms)
    return s[2:] if s.startswith("+ ") else s


# ---------------------------------------------------------------------------------------------------- calcul
def levels(x, tol):
    """Groupes d'indices de valeurs propres dégénérées (x triés par ordre décroissant)."""
    out, k = [], 0
    while k < len(x):
        j = k
        while j + 1 < len(x) and abs(x[j + 1] - x[k]) < tol:
            j += 1
        out.append(list(range(k, j + 1)))
        k = j + 1
    return out


def fill(x, n_e, tol=1e-6):
    """Aufbau, niveau par niveau ; un niveau dégénéré partiellement rempli partage ses électrons également
    (moyenne sur le sous-espace dégénéré). Renvoie occupations et excès de spin α − β par OM (règle de Hund)."""
    occ = np.zeros(len(x))
    spin = np.zeros(len(x))
    left = n_e
    for g in levels(x, tol):
        put = min(2 * len(g), left)
        unp = min(put, 2 * len(g) - put)                      # électrons non appariés du niveau (Hund)
        for i in g:
            occ[i] = put / len(g)
            spin[i] = unp / len(g)
        left -= put
    return occ, spin


def _hmo(A, n_e, tol):
    w, V = np.linalg.eigh(A)
    order = np.argsort(-w, kind="stable")
    x, C = w[order], V[:, order]
    # phase reproductible : premier coefficient non nul positif
    for i in range(C.shape[1]):
        nz = np.flatnonzero(np.abs(C[:, i]) > 1e-8)
        if nz.size and C[nz[0], i] < 0:
            C[:, i] *= -1
    occ, spin = fill(x, n_e, tol)
    return x, C, occ, spin


def _residue_energy(A, mu, n_e, tol):
    """Énergie π (coefficient de β) du système privé de l'atome μ, avec n_e électrons."""
    keep = [i for i in range(len(A)) if i != mu]
    if not keep:
        return 0.0 if n_e == 0 else None
    if n_e < 0 or n_e > 2 * len(keep):
        return None
    sub = A[np.ix_(keep, keep)]
    x, _, occ, _ = _hmo(sub, n_e, tol)
    return float(occ @ x)


def _localized_reference(mol, A, n_e, tol, cap=5000):
    """Référence localisée de l'énergie de délocalisation : doubles liaisons isolées (éthylène, C=O, C=N…) sur
    les atomes à 1 électron π, doublets libres isolés sur les atomes à 2 électrons π, centres isolés pour le reste ;
    les N_π électrons occupent ces niveaux localisés par aufbau. Parmi les couplages de cardinal maximal, on garde
    la référence la plus stable (DE minimale, estimation prudente)."""
    n = mol.n
    cand = [(i, j) for i, j, _ in mol.bonds if mol.atoms[i].Z == 1 and mol.atoms[j].Z == 1]
    best_size, matchings = 0, []
    nb = _adjacency(n, [(i, j) for i, j in cand])

    def rec(v, used, cur):
        nonlocal best_size
        if len(matchings) > cap:
            return
        if v == n:
            if len(cur) > best_size:
                best_size, matchings[:] = len(cur), [list(cur)]
            elif len(cur) == best_size:
                matchings.append(list(cur))
            return
        # borne : même en couplant tous les sommets restants on ne dépasse pas le meilleur
        if len(cur) + (n - v) // 2 < best_size:
            return
        if v in used:
            rec(v + 1, used, cur)
            return
        for w in sorted(nb[v]):
            if w > v and w not in used:
                rec(v + 1, used | {v, w}, cur + [(v, w)])
        rec(v + 1, used | {v}, cur)

    rec(0, frozenset(), [])
    if not matchings:
        matchings = [[]]
    best = None
    for M in matchings:
        lv = []                                       # niveaux localisés (x)
        paired = set()
        for i, j in M:
            paired |= {i, j}
            sub = A[np.ix_([i, j], [i, j])]
            lv.extend(np.linalg.eigvalsh(sub).tolist())
        for i in range(n):
            if i not in paired:
                lv.append(A[i, i])
        lv = np.array(sorted(lv, reverse=True))
        occ, _ = fill(lv, n_e, tol)
        e = float(occ @ lv)
        if best is None or e > best[0]:
            best = (e, M)
    return best


def _hess_schaad(mol, kek):
    """REPE de Hess–Schaad pour un hydrocarbure neutre à couche fermée : (E_π − Σ E_liaisons) / N_π, la somme
    étant moyennée sur les structures de Kekulé. Nombre de H d'un carbone = 3 − degré π."""
    if any(a.symbol != "C" for a in mol.atoms) or not kek:
        return None
    deg = [0] * mol.n
    for i, j, _ in mol.bonds:
        deg[i] += 1
        deg[j] += 1
    tot = []
    for K in kek:
        dbl = {(min(i, j), max(i, j)) for i, j in K}
        e = 0.0
        for i, j, _ in mol.bonds:
            hi, hj = sorted((3 - deg[i], 3 - deg[j]), reverse=True)
            kind = "=" if (min(i, j), max(i, j)) in dbl else "-"
            key = (kind, hi, hj)
            if key not in HESS_SCHAAD:
                return None
            e += HESS_SCHAAD[key]
        tot.append(e)
    return sum(tot) / len(tot)


def run_huckel(molecule, n_pi=None, charge=0, params=None) -> HuckelResult:
    """Calcul Hückel simple complet.

    molecule : Molecule, dictionnaire (format JSON du README ou du catalogue /huckel), ou SMILES (RDKit).
    n_pi : nombre d'électrons π ; par défaut Σ Z_μ − charge. charge : charge du système π (ignorée si n_pi est
    donné, sauf pour la vérification Σ Q = charge, qui prend alors charge = Σ Z − n_pi)."""
    P = merge_params(params)
    tol = P["degeneracy_tol"]
    if isinstance(molecule, str):
        mol = molecule_from_smiles(molecule, P)
    elif isinstance(molecule, dict):
        mol = molecule_from_dict(molecule, P)
    else:
        mol = molecule
    if charge and not mol.charge:
        mol.charge = int(charge)
    n = mol.n
    Zs = np.array([a.Z for a in mol.atoms], dtype=float)
    if n_pi is None:
        n_pi = int(round(Zs.sum())) - mol.charge
    else:
        mol.charge = int(round(Zs.sum())) - int(n_pi)
    if not 0 <= n_pi <= 2 * n:
        raise ValueError(f"{n_pi} électrons π impossibles pour {n} centres (vérifier la charge)")
    notes = []

    # ---- matrice de Hückel
    A = np.zeros((n, n))
    for i, a in enumerate(mol.atoms):
        A[i, i] = a.h
    for i, j, k in mol.bonds:
        A[i, j] = A[j, i] = k
    x, C, occ, spin = _hmo(A, n_pi, tol)
    lv = levels(x, tol)
    occupied = [i for i in range(n) if occ[i] > 1e-9]
    vacant_any = [i for i in range(n) if occ[i] < 2 - 1e-9]
    homo = max(occupied) if occupied else None
    lumo = min(vacant_any) if vacant_any else None
    somo = [i for i in range(n) if 1e-9 < occ[i] < 2 - 1e-9]
    lev_of = {i: g for g in lv for i in g}
    xH = x[homo] if homo is not None else None
    xL = x[lumo] if lumo is not None else None

    # ---- 1. énergies
    E_pi = float(occ @ x)
    ref = _localized_reference(mol, A, n_pi, tol)
    E_ref = ref[0] if ref else None
    DE = E_pi - E_ref if E_ref is not None else None
    DE_e = DE / n_pi if DE is not None and n_pi else None
    beta_eV = P["beta_eV"]
    gap = float(xH - xL) if xH is not None and xL is not None else None
    gap_eV = abs(beta_eV) * gap if gap is not None and beta_eV else None
    lam = EV_NM / gap_eV if gap_eV and gap_eV > 1e-9 else None

    # ---- 2. populations
    Pm = (C * occ) @ C.T
    q = np.diag(Pm).copy()
    Q = Zs - q
    p = [float(Pm[i, j]) for i, j, _ in mol.bonds]
    tbo = [1.0 + v for v in p]
    nb = _adjacency(n, mol.bonds)
    F = [math.sqrt(3) - sum(Pm[m, v] for v in nb[m]) for m in range(n)]
    dip = None
    if all(a.xyz is not None for a in mol.atoms) and n > 1:
        r = np.array([a.xyz for a in mol.atoms], dtype=float)
        r0 = r.mean(axis=0) if mol.charge else np.zeros(3)
        mu_v = (Q[:, None] * (r - r0)).sum(axis=0) * E_ANG_DEBYE
        dip = {"vector_D": mu_v.tolist(), "norm_D": float(np.linalg.norm(mu_v)),
               "origin": "centre géométrique (ion : dépend de l'origine)" if mol.charge else "indépendant de l'origine"}

    # ---- 3. réactivité locale
    def level_density(i):
        if i is None:
            return None
        g = lev_of[i]
        return (C[:, g] ** 2).mean(axis=1)

    f_minus = level_density(homo)
    f_plus = level_density(lumo)
    f_zero = (f_minus + f_plus) / 2 if f_minus is not None and f_plus is not None else None
    dual = f_plus - f_minus if f_minus is not None and f_plus is not None else None
    nonzero = np.abs(x) > 1e-6
    if not nonzero.all():
        notes.append("OM non liante (x = 0) exclue des superdélocalisabilités.")
    # convention de la page /huckel (polycopié) : |x_i| ; une OM à moitié pleine compte pour n_i/2
    S_E = [2 * sum(occ[i] / 2 * C[m, i] ** 2 / abs(x[i]) for i in range(n) if occ[i] > 1e-9 and nonzero[i]) for m in range(n)]
    S_N = [2 * sum((2 - occ[i]) / 2 * C[m, i] ** 2 / abs(x[i]) for i in range(n) if occ[i] < 1e-9 and nonzero[i])
           for m in range(n)]
    S_R = [(a + b) / 2 for a, b in zip(S_E, S_N)]
    # énergies de localisation de Wheland (coefficient de β, unités |β|) : L = E_π(molécule) − E_π(résidu)
    #   L⁺ : attaque électrophile, le résidu garde N_π − 2 électrons ; L⁻ : nucléophile, N_π ; L· : radicalaire, N_π − 1
    def loc(m, ne):
        e = _residue_energy(A, m, ne, tol)
        return None if e is None else E_pi - e
    L_plus = [loc(m, n_pi - 2) for m in range(n)]
    L_minus = [loc(m, n_pi) for m in range(n)]
    L_rad = [loc(m, n_pi - 1) for m in range(n)]
    # polarisabilités (couche fermée) : π_μν = 4 Σ_occ Σ_vac c_μi c_νi c_μa c_νa / (x_i − x_a), unités 1/|β|
    closed = all(abs(o) < 1e-9 or abs(o - 2) < 1e-9 for o in occ) and gap is not None and gap > P["gap_threshold"]
    pol_aa = pol_self = pol_bond = None
    if closed:
        occ_i = [i for i in range(n) if occ[i] > 1]
        vac_a = [a for a in range(n) if occ[a] < 1]
        Pi = np.zeros((n, n))
        for i in occ_i:
            for a in vac_a:
                u = C[:, i] * C[:, a]
                Pi += 4 * np.outer(u, u) / (x[i] - x[a])
        pol_aa = Pi
        pol_self = np.diag(Pi).copy()
        # polarisabilité liaison–liaison : ∂p_μν/∂k_ρσ = 2 Σ_i Σ_a (c_μa c_νi + c_μi c_νa)(c_ρa c_σi + c_ρi c_σa)/(x_i − x_a)
        nbnd = len(mol.bonds)
        Bm = np.zeros((nbnd, nbnd))
        for i in occ_i:
            for a in vac_a:
                t = np.array([C[u, a] * C[v, i] + C[u, i] * C[v, a] for u, v, _ in mol.bonds])
                Bm += 2 * np.outer(t, t) / (x[i] - x[a])
        pol_bond = Bm
    else:
        notes.append("Polarisabilités non calculées : définies ici pour une couche fermée (écart HO–BV non nul).")

    # ---- 4. réactivité globale (DFT conceptuelle, Koopmans) : IP = −α − x_HO β, EA = −α − x_BV β
    G = {"in_eV": False}
    if xH is not None and xL is not None:
        alpha = P["alpha_eV"]
        b = abs(beta_eV) if (alpha is not None and beta_eV) else 1.0
        a0 = -alpha if alpha is not None and beta_eV else 0.0
        IP = a0 + xH * b                 # −α − x β avec β = −|β|
        EA = a0 + xL * b
        chi = (IP + EA) / 2
        eta = (IP - EA) / 2
        G.update({"IP": IP, "EA": EA, "chi": chi, "mu": -chi, "eta": eta,
                  "S": 1 / (2 * eta) if eta > 1e-9 else None,
                  "omega": (chi ** 2) / (2 * eta) if alpha is not None and beta_eV and eta > 1e-9 else None,
                  "nucleophilicity": (xH - P["nucleophilicity_ref_x"]) * b,
                  "in_eV": bool(alpha is not None and beta_eV)})
        if not G["in_eV"]:
            G["note"] = ("α non donné : IP, EA, χ s'écrivent −α + v|β| et μ = α − χ'|β| ; η, S et la nucléophilie "
                         "(relative à l'éthylène) sont en unités |β| ; ω est omis (donner alpha_eV et beta_eV).")
    # ---- 5. radicaux
    rho = (C ** 2) @ spin
    mult = int(round(spin.sum())) + 1
    Qmc = P["mcconnell_Q_mT"]
    hfc = [Qmc * rho[m] if mol.atoms[m].symbol == "C" and len(nb[m]) <= 2 else None for m in range(n)]

    # ---- 6. aromaticité et topologie
    comps = _components(nb)
    rings = len(mol.bonds) - n + len(comps)
    arom = {"rings": rings}
    if rings == 1 and len(comps) == 1 and len(mol.bonds) == n:
        if n_pi % 4 == 2:
            v, vt = "aromatique (4n+2)", "antiaromatique à l'état triplet (Baird)"
        elif n_pi % 4 == 0:
            v, vt = "antiaromatique (4n)", "aromatique à l'état triplet (Baird)"
        else:
            v, vt = "nombre impair d'électrons π : règle non applicable", "—"
        arom.update({"verdict": f"monocycle à {n_pi} e⁻ π : {v}", "triplet": vt})
    elif rings == 0:
        arom["verdict"] = "acyclique : non applicable"
    else:
        arom["verdict"] = f"{rings} cycles : règle 4n+2 non applicable (voir DE, REPE)"
    degs = [(float(x[g[0]]), len(g)) for g in lv]
    binA = np.zeros((n, n))
    for i, j, _ in mol.bonds:
        binA[i, j] = binA[j, i] = 1
    graph_energy = float(np.abs(np.linalg.eigvalsh(binA)).sum())
    dg = [len(s) for s in nb]
    randic = float(sum((dg[i] * dg[j]) ** -0.5 for i, j, _ in mol.bonds))
    nk = count_matchings(n, mol.bonds, perfect=True)
    hz = count_matchings(n, mol.bonds, perfect=False, limit_atoms=40)
    poly = char_poly(A) if n <= 40 else None
    REPE = None
    if mol.charge == 0 and closed and nk:
        Ehs = _hess_schaad(mol, kekule_structures(n, mol.bonds))
        REPE = (E_pi - Ehs) / n_pi if Ehs is not None else None
    if REPE is None:
        notes.append("REPE (Hess–Schaad) : définie ici pour les hydrocarbures neutres à couche fermée ayant une structure de Kekulé.")
    if not closed:
        notes.append("Couche ouverte ou écart nul : HO et BV appartiennent au même niveau (f⁺ = f⁻ = densité du SOMO).")

    # ---- vérifications internes
    chk = {
        "sum_q": {"value": float(q.sum()), "expected": n_pi, "ok": bool(abs(q.sum() - n_pi) < 1e-8)},
        "sum_Q": {"value": float(Q.sum()), "expected": mol.charge, "ok": bool(abs(Q.sum() - mol.charge) < 1e-8)},
        "P_symmetric": {"ok": bool(np.allclose(Pm, Pm.T, atol=1e-10))},
        "P2_eq_2P": ({"residual": float(np.abs(Pm @ Pm - 2 * Pm).max()), "ok": bool(np.allclose(Pm @ Pm, 2 * Pm, atol=1e-8))}
                     if all(abs(o) < 1e-9 or abs(o - 2) < 1e-9 for o in occ) else {"ok": None, "note": "couche ouverte"}),
        "C_orthonormal": {"ok": bool(np.allclose(C.T @ C, np.eye(n), atol=1e-8))},
    }
    labels = [f"{a.symbol}{m + 1}" for m, a in enumerate(mol.atoms)]
    tolist = lambda v: None if v is None else np.asarray(v).tolist()
    return HuckelResult(
        name=mol.name, n=n, n_pi=int(n_pi), charge=int(mol.charge), atoms=labels,
        types=[a.type or a.symbol for a in mol.atoms], bonds=[(i, j, float(k)) for i, j, k in mol.bonds],
        orbital_energies=x.tolist(), occupations=occ.tolist(), homo=homo, lumo=lumo, somo=somo,
        E_pi=E_pi, E_ref=E_ref, DE=DE, DE_per_electron=DE_e, REPE=REPE, gap=gap, gap_eV=gap_eV, lambda_nm=lam,
        IP=G.get("IP"), EA=G.get("EA"),
        C=C.tolist(), P=Pm.tolist(), q=q.tolist(), Q=Q.tolist(), p=p, total_bond_order=tbo, free_valence=F,
        dipole_pi=dip, f_minus=tolist(f_minus), f_plus=tolist(f_plus), f_zero=tolist(f_zero), dual=tolist(dual),
        S_E=S_E, S_N=S_N, S_R=S_R, L_plus=L_plus, L_minus=L_minus, L_rad=L_rad,
        pol_aa=tolist(pol_aa), pol_self=tolist(pol_self), pol_bond=tolist(pol_bond),
        global_reactivity=G, spin_density=rho.tolist(), multiplicity=mult, hyperfine_McConnell=hfc,
        aromaticity_rule=arom, closed_shell=bool(closed), degeneracies=degs, char_poly=poly,
        n_kekule=nk, hosoya_index=hz, randic_index=randic, graph_energy=graph_energy, checks=chk,
        params={k: v for k, v in P.items() if k != "atoms"}, notes=notes)


# ---------------------------------------------------------------------------------------------------- figure
def plot(res: HuckelResult, mol: Molecule | None, path):
    """Diagramme des niveaux (gauche) et charges nettes π sur la molécule (droite)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.8), gridspec_kw={"width_ratios": [1, 1.6]})
    x = res.orbital_energies
    for g in levels(x, 1e-6):
        w = 0.6 / len(g)
        for k, i in enumerate(g):
            x0 = -0.3 + k * w + 0.05 * w
            a1.plot([x0, x0 + 0.9 * w], [x[i]] * 2, color="#333", lw=2)
            o = res.occupations[i]
            xm = x0 + 0.45 * w
            if o > 1.5:
                a1.annotate("", (xm - 0.03, x[i] + 0.18), (xm - 0.03, x[i] - 0.12), arrowprops=dict(arrowstyle="-|>", lw=1))
                a1.annotate("", (xm + 0.03, x[i] - 0.18), (xm + 0.03, x[i] + 0.12), arrowprops=dict(arrowstyle="-|>", lw=1))
            elif o > 0.01:
                a1.annotate("", (xm, x[i] + 0.18), (xm, x[i] - 0.12), arrowprops=dict(arrowstyle="-|>", lw=1, alpha=min(1, o + .2)))
        a1.text(0.36, x[g[0]], f"α {'+' if x[g[0]] >= 0 else '−'} {abs(x[g[0]]):.3f}β", va="center", fontsize=8)
    a1.invert_yaxis()                         # β < 0 : x grand = énergie basse, en bas
    a1.set_xlim(-0.4, 0.9)
    a1.set_xticks([])
    a1.set_ylabel("x   (ε = α + xβ, β < 0 : énergie croissante vers le haut)")
    a1.set_title("Niveaux d'énergie π")
    n = res.n
    if mol is not None and all(a.xyz is not None for a in mol.atoms):
        r = np.array([a.xyz[:2] for a in mol.atoms])
    else:
        t = np.linspace(0, 2 * np.pi, n, endpoint=False)
        r = np.c_[np.cos(t), np.sin(t)] * max(1.0, n / 4)
    for (i, j, _), pb in zip(res.bonds, res.p):
        a2.plot(*r[[i, j]].T, color="#888", lw=1 + 2 * max(0, pb))
        a2.text(*(r[i] + r[j]) / 2, f"{pb:.2f}", fontsize=7, ha="center", va="center", color="#555",
                bbox=dict(fc="white", ec="none", pad=0.5))
    for m in range(n):
        Qm = res.Q[m]
        col = "#d62728" if Qm < -0.005 else "#1f77b4" if Qm > 0.005 else "#555"
        a2.scatter(*r[m], s=60 + 3000 * abs(Qm), color=col, alpha=0.3, edgecolors=col)
        a2.text(r[m][0], r[m][1] + 0.28, f"{res.atoms[m]}\n{Qm:+.2f}", ha="center", fontsize=8, color=col)
    a2.set_aspect("equal")
    a2.axis("off")
    a2.set_title("Charges nettes π Q (rouge < 0, bleu > 0) et ordres de liaison π")
    fig.suptitle(f"{res.name or 'molécule'} : Hückel simple, {res.n_pi} e⁻ π")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------------------------------- CLI
def _load(path, key=None, params=None):
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(d, dict) and not ({"atoms", "atomes", "smiles"} & set(d)):     # catalogue {clé: molécule}
        if key is None:
            raise SystemExit(f"{path} est un catalogue : choisir --key parmi {', '.join(d)}")
        if key not in d:
            raise SystemExit(f"clé {key} absente de {path}")
        d = d[key]
        d.setdefault("name", d.get("titre") or key)
    return d


def main(argv=None):
    ap = argparse.ArgumentParser(description="Hückel simple : descripteurs d'un système π (voir l'en-tête du fichier).")
    ap.add_argument("molecule", nargs="?", help="fichier JSON (molécule ou catalogue de la page /huckel)")
    ap.add_argument("--key", help="clé de la molécule dans un catalogue (examples/09_huckel/molecules.json)")
    ap.add_argument("--smiles", help="SMILES (RDKit requis) au lieu d'un fichier")
    ap.add_argument("--charge", type=int, help="charge du système π (remplace celle du fichier)")
    ap.add_argument("--n-pi", type=int, help="nombre d'électrons π (remplace Σ Z − charge)")
    ap.add_argument("--params", help="fichier JSON de paramètres (même structure que DEFAULT_PARAMS, partiel)")
    ap.add_argument("--alpha", type=float, help="α en eV (IP, EA, χ, ω en eV)")
    ap.add_argument("--beta", type=float, help="β en eV (négatif ; défaut −2,7)")
    ap.add_argument("--out", help="résultats JSON")
    ap.add_argument("--csv", help="préfixe des tableaux CSV (_atomes.csv, _liaisons.csv)")
    ap.add_argument("--plot", nargs="?", const="", help="figure PNG (niveaux et charges) ; chemin facultatif")
    ap.add_argument("--quiet", action="store_true", help="pas de tableau à l'écran")
    a = ap.parse_args(argv)
    params = json.loads(Path(a.params).read_text(encoding="utf-8")) if a.params else {}
    if a.alpha is not None:
        params["alpha_eV"] = a.alpha
    if a.beta is not None:
        params["beta_eV"] = a.beta
    if a.smiles:
        d = {"smiles": a.smiles}
    elif a.molecule:
        d = _load(a.molecule, a.key, params)
    else:
        ap.error("donner un fichier JSON ou --smiles")
    if a.charge is not None:
        d["charge"] = a.charge
    mol = molecule_from_dict(d, params)
    res = run_huckel(mol, n_pi=a.n_pi, params=params)
    if not a.quiet:
        print(res.table())
    stem = Path(a.out).with_suffix("") if a.out else Path(a.key or (Path(a.molecule).stem if a.molecule else "smiles"))
    if a.out:
        res.to_json(a.out)
        print(f"\nJSON : {a.out}", file=sys.stderr)
    if a.csv:
        for f in res.to_csv(a.csv):
            print(f"CSV : {f}", file=sys.stderr)
    if a.plot is not None:
        p = plot(res, mol, a.plot or f"{stem}_huckel.png")
        print(f"figure : {p}", file=sys.stderr)
    bad = [k for k, v in res.checks.items() if v.get("ok") is False]
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

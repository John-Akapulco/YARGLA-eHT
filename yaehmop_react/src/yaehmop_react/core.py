"""Socle numérique : résolution HC = SCε, base de Löwdin, occupations, niveaux dégénérés, orbitales frontières.

Conventions (docs/formulas.md) :
  * C : vecteurs propres en colonnes, normés Cᵀ S C = 1 ; ε croissants (eV).
  * S^{1/2} = U s^{1/2} Uᵀ (S = U s Uᵀ, valeurs propres s > 1e-8 exigées) ; C̃ = S^{1/2} C est orthonormée (C̃ᵀC̃ = 1).
  * Occupations : aufbau par niveau ; un niveau dégénéré (|Δε| < deg_tol, 1e-3 eV par défaut) partiellement rempli
    partage ses électrons également entre ses OM, ce qui moyenne les densités sur le sous-espace dégénéré (résultat
    indépendant de la base choisie par la diagonalisation). Spin : règle de Hund par défaut, ou 2S imposé.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.linalg as sl

DEG_TOL = 1e-3


def solve(H, S):
    """ε (croissants) et C (colonnes, Cᵀ S C = 1) du problème généralisé HC = SCε."""
    H = np.asarray(H)
    S = np.asarray(S)
    if not np.allclose(H, H.conj().T, atol=1e-10) or not np.allclose(S, S.conj().T, atol=1e-10):
        raise ValueError("H et S doivent être symétriques (hermitiennes)")
    eps, C = sl.eigh(H, S)
    return eps, C


def sqrt_overlap(S, tol=1e-8):
    """S^{1/2} et S^{-1/2} par diagonalisation (S = U s Uᵀ) ; erreur si une valeur propre est ≤ tol."""
    s, U = np.linalg.eigh(S)
    if s.min() <= tol:
        raise ValueError(f"S presque singulière (plus petite valeur propre {s.min():.2e}) : base linéairement dépendante")
    return (U * np.sqrt(s)) @ U.conj().T, (U / np.sqrt(s)) @ U.conj().T


def levels(eps, tol=DEG_TOL):
    """Groupes d'indices d'OM dégénérées (ε croissants) : deux OM consécutives à moins de tol sont du même niveau."""
    out, k = [], 0
    while k < len(eps):
        j = k
        while j + 1 < len(eps) and abs(eps[j + 1] - eps[j]) < tol:
            j += 1
        out.append(list(range(k, j + 1)))
        k = j + 1
    return out


def _fill(eps, n, tol, cap):
    """n électrons de même spin (cap = 1) ou appariés (cap = 2) placés niveau par niveau, partage égal dans un niveau."""
    occ = np.zeros(len(eps))
    left = float(n)
    for g in levels(eps, tol):
        if left <= 1e-12:
            break
        put = min(cap * len(g), left)
        occ[g] = put / len(g)
        left -= put
    if left > 1e-9:
        raise ValueError(f"{n} électrons : plus que la base ne peut en contenir")
    return occ


def occupations(eps, n_el, spin=None, tol=DEG_TOL):
    """Occupations totales, α et β.

    spin : None → règle de Hund (électrons non appariés d'un niveau dégénéré partiellement rempli de même spin) ;
           entier 2S → n_α = (N + 2S)/2, n_β = (N − 2S)/2, remplis séparément."""
    if spin is None:
        occ = _fill(eps, n_el, tol, 2)
        a = np.zeros_like(occ)
        b = np.zeros_like(occ)
        for g in levels(eps, tol):
            put = occ[g].sum()
            unp = min(put, 2 * len(g) - put)            # électrons non appariés du niveau (Hund)
            a[g] = (put + unp) / 2 / len(g)
            b[g] = (put - unp) / 2 / len(g)
        return occ, a, b
    na, nb = (n_el + spin) / 2, (n_el - spin) / 2
    if na < 0 or nb < 0 or abs(na - round(na)) > 1e-9:
        raise ValueError(f"2S = {spin} incompatible avec {n_el} électrons")
    a = _fill(eps, na, tol, 1)
    b = _fill(eps, nb, tol, 1)
    return a + b, a, b


@dataclass
class Frontier:
    homo: int | None                 # dernière OM (indice) occupée
    lumo: int | None                 # première OM non pleine
    homo_level: list                 # OM du niveau HO (dégénérescence)
    lumo_level: list
    somo: list                       # OM à occupation partielle

    @property
    def open_shell(self):
        return bool(self.somo)


def frontier(eps, occ, tol=DEG_TOL):
    """HO : plus haute OM occupée ; BV : plus basse OM non pleine. Couche ouverte : HO = BV = SOMO (même niveau)."""
    lv = levels(eps, tol)
    lev_of = {i: g for g in lv for i in g}
    occd = [i for i in range(len(eps)) if occ[i] > 1e-9]
    notfull = [i for i in range(len(eps)) if occ[i] < 2 - 1e-9]
    homo = max(occd) if occd else None
    lumo = min(notfull) if notfull else None
    return Frontier(homo=homo, lumo=lumo, homo_level=lev_of[homo] if homo is not None else [],
                    lumo_level=lev_of[lumo] if lumo is not None else [],
                    somo=[i for i in range(len(eps)) if 1e-9 < occ[i] < 2 - 1e-9])


@dataclass
class Solution:
    """Solution d'un calcul EHT moléculaire, base de Löwdin comprise."""
    eps: np.ndarray
    C: np.ndarray                    # Cᵀ S C = 1
    Ct: np.ndarray                   # C̃ = S^{1/2} C (orthonormée)
    S: np.ndarray
    H: np.ndarray
    S_half: np.ndarray
    S_mhalf: np.ndarray
    occ: np.ndarray
    occ_a: np.ndarray
    occ_b: np.ndarray
    front: Frontier
    orb_atom: np.ndarray
    n_atoms: int
    Z: np.ndarray                    # électrons de valence par atome
    n_el: float
    charge: int
    deg_tol: float

    def atom_sum(self, v):
        """Somme par atome d'une quantité définie par orbitale atomique."""
        out = np.zeros(self.n_atoms)
        np.add.at(out, self.orb_atom, v)
        return out


def build(H, S, orb_atom, Z, n_el, charge=0, spin=None, deg_tol=DEG_TOL) -> Solution:
    eps, C = solve(H, S)
    Sh, Smh = sqrt_overlap(S)
    occ, a, b = occupations(eps, n_el, spin, deg_tol)
    return Solution(eps=eps, C=C, Ct=Sh @ C, S=np.asarray(S), H=np.asarray(H), S_half=Sh, S_mhalf=Smh, occ=occ,
                    occ_a=a, occ_b=b, front=frontier(eps, occ, deg_tol), orb_atom=np.asarray(orb_atom),
                    n_atoms=len(Z), Z=np.asarray(Z, dtype=float), n_el=float(n_el), charge=int(charge), deg_tol=deg_tol)


def from_run(run, spin=None, deg_tol=DEG_TOL) -> Solution:
    """Solution à partir d'un calcul bind (io.BindRun, molécule)."""
    if len(run.H) != 1:
        raise ValueError("calcul périodique : utiliser yaehmop_react.solid")
    return build(run.H[0], run.S[0], run.orb_atom, run.Z, run.n_electrons, run.charge, spin, deg_tol)


def compare_with_bind(eps, run, dos_degen_tol=1e-3):
    """Écart entre les ε recalculés et ceux de bind (courbe DOS), niveau par groupe : bind ne garde qu'une énergie
    (la plus basse) par groupe de niveaux distants de moins de DOS_DEGEN_TOL = 1 meV, stockée en simple précision.
    Renvoie (écart max, tolérance de chaque comparaison, ok)."""
    eb = np.asarray(run.energies_bind)
    e = np.sort(np.asarray(eps))
    if len(e) != len(eb):
        raise ValueError(f"{len(e)} niveaux recalculés, {len(eb)} chez bind")
    dev, ok = 0.0, True
    i = 0
    while i < len(e):
        j = i + 1
        while j < len(e) and eb[j] == eb[i]:       # même groupe chez bind (énergie recopiée)
            j += 1
        d = abs(e[i] - eb[i])
        tol = max(1e-6, abs(eb[i]) * 2.0 ** -24) + 5e-7   # demi-ulp float + arrondi d'impression à 6 décimales
        ok &= d <= tol and all(e[k] - e[k - 1] < dos_degen_tol for k in range(i + 1, j))
        dev = max(dev, d)
        i = j
    return dev, bool(ok)

"""Réponse et réactivité locale avancée : polarisabilités atome-atome, superdélocalisabilités, énergies de localisation.

Polarisabilités pol[A, B] = ∂q_B/∂δ_A (q = population de Löwdin, δ_A > 0 monte les niveaux des OA de A), par somme
sur les états. Formule générale (n_i occupations, ρ_B(i, j) = Σ_{ν∈B} C̃_νi C̃_νj, V = ∂H/∂δ_A) :
    pol[A, B] = Σ_{i≠j, ε_i≠ε_j} 2 n_i V_ji ρ_B(i, j)/(ε_i − ε_j)
qui se réduit en couche fermée à 4 Σ_{i occ} Σ_{a vide} V_ai ρ_B(i, a)/(ε_i − ε_a). Trois modes :
  * « lowdin » (formule de la spécification) : perturbation des énergies des OA orthogonalisées de A dans
    H̃ = S^{-1/2} H S^{-1/2} : V_ai = Σ_{μ∈A} C̃_μa C̃_μi. Matrice symétrique ; pol[A, A] < 0.
  * « hii » : perturbation des H_μμ bruts de A (H_ij inchangés) : V_ai = Σ_{μ∈A} C_μa C_μi.
  * « full_response » : H_μμ de A perturbés et H_ij recalculés par Wolfsberg–Helmholz pondéré, comme dans bind
    (H_ij = K' S_ij (H_ii + H_jj)/2, K' = K + Δ² + Δ⁴(1 − K), Δ = (H_ii − H_jj)/(H_ii + H_jj), K = 1,75).
Chaque mode est validé par différence finie de son propre hamiltonien (pas ±1e-3 eV, tests/test_response.py).

Superdélocalisabilités (ε_R : défaut milieu du gap HO–BV ; Löwdin) :
    S_E[A] = 2 Σ_{i occ} ρ_A(i)/(ε_R − ε_i) ; S_N[A] = 2 Σ_{a vide} ρ_A(a)/(ε_a − ε_R) ; S_R = (S_E + S_N)/2  (eV⁻¹)
Option π : sommes restreintes aux OM π (poids π > 0,5), ε_R au milieu du gap π.

Énergies de localisation (EXPÉRIMENTAL, type Wheland) : l'orbitale réactive de A (par défaut la p normale au plan
moyen) est retirée de la base ; résidu à N − k électrons ; k = 2 (L⁺, attaque électrophile), 0 (L⁻, nucléophile),
1 (L•, radicalaire) :
    L[A] = E_el(résidu, N − k) + k H_pp(A) − E_el(molécule, N)        (eV, E_el = Σ n_i ε_i)
Les k électrons sortis du système sont comptés à l'énergie H_pp de l'orbitale retirée : c'est l'équivalent EHT de
la référence α = 0 du Hückel simple. Plus L est petit, plus le site est réactif. Géométrie figée, pas de répulsion.
"""
from __future__ import annotations

import numpy as np

from . import core, local

K_WH = 1.75


def wolfsberg_helmholz(diag, S, K=K_WH, weighted=True):
    """H complet à partir de ses éléments diagonaux et de S (formule de bind)."""
    A, B = np.meshgrid(diag, diag, indexing="ij")
    Kp = K + ((A - B) / (A + B)) ** 2 + ((A - B) / (A + B)) ** 4 * (1 - K) if weighted else np.full_like(A, K)
    H = Kp * S * (A + B) / 2
    np.fill_diagonal(H, diag)
    return H


def dwh_ddiag(diag, S, mask, K=K_WH):
    """∂H/∂δ quand les H_μμ des OA de mask montent de δ (H_ij recalculés par WH pondéré)."""
    A, B = np.meshgrid(diag, diag, indexing="ij")
    s = A + B
    D = (A - B) / s
    Kp = K + D ** 2 + D ** 4 * (1 - K)
    dK = 2 * D + 4 * D ** 3 * (1 - K)
    dDa, dDb = 2 * B / s ** 2, -2 * A / s ** 2
    ga = Kp / 2 + s / 2 * dK * dDa          # ∂g/∂H_ii, g = K'(H_ii + H_jj)/2
    gb = Kp / 2 + s / 2 * dK * dDb          # ∂g/∂H_jj
    m = np.asarray(mask, dtype=float)
    V = S * (ga * m[:, None] + gb * m[None, :])
    np.fill_diagonal(V, m)
    return V


def _perturbation(sol, A, mode):
    mask = sol.orb_atom == A
    if mode == "lowdin":
        return sol.Ct[mask].T @ sol.Ct[mask]                   # V_ji en base des OM
    if mode == "hii":
        return sol.C[mask].T @ sol.C[mask]
    if mode == "full_response":
        return sol.C.T @ dwh_ddiag(np.diag(sol.H), sol.S, mask) @ sol.C
    raise ValueError("mode : lowdin, hii ou full_response")


def polarizabilities(sol, mode="lowdin"):
    """Matrice pol[A, B] = ∂q_B(Löwdin)/∂δ_A."""
    e, n = sol.eps, sol.occ
    dE = e[:, None] - e[None, :]                               # ε_i − ε_j
    ok = np.abs(dE) > 1e-8
    W = np.where(ok, 2 * n[:, None] / np.where(ok, dE, 1.0), 0.0)   # W_ij = 2 n_i/(ε_i − ε_j)
    P = np.zeros((sol.n_atoms, sol.n_atoms))
    rho = [sol.Ct[sol.orb_atom == B].T @ sol.Ct[sol.orb_atom == B] for B in range(sol.n_atoms)]   # ρ_B(i, j)
    for A in range(sol.n_atoms):
        V = _perturbation(sol, A, mode)
        for B in range(sol.n_atoms):
            P[A, B] = np.sum(W * V.T * rho[B])                 # Σ_ij 2 n_i V_ji ρ_B(i, j)/(ε_i − ε_j)
    return P


def finite_difference_polarizabilities(sol, mode="lowdin", h=1e-3):
    """Même matrice par différence finie centrée (pas h en eV) sur le hamiltonien du mode choisi."""
    P = np.zeros((sol.n_atoms, sol.n_atoms))
    Ht = sol.S_mhalf @ sol.H @ sol.S_mhalf
    for A in range(sol.n_atoms):
        mask = sol.orb_atom == A
        q = []
        for d in (h, -h):
            if mode == "lowdin":
                e, Ct = np.linalg.eigh(Ht + d * np.diag(mask.astype(float)))
            else:
                diag = np.diag(sol.H) + d * mask
                H = sol.H + np.diag(d * mask.astype(float)) if mode == "hii" else wolfsberg_helmholz(diag, sol.S)
                e, C = core.solve(H, sol.S)
                Ct = sol.S_half @ C
            occ = core.occupations(e, sol.n_el, None, sol.deg_tol)[0]
            q.append(sol.atom_sum((Ct ** 2) @ occ))
        P[A] = (q[0] - q[1]) / (2 * h)
    return P


def superdelocalizability(sol, eps_R=None, pi_w=None, threshold=0.5):
    """S_E, S_N, S_R (eV⁻¹, Löwdin) ; ε_R par défaut au milieu du gap (π si pi_w est donné)."""
    rho = local.orbital_densities(sol, "lowdin")
    sel = np.ones(len(sol.eps), bool) if pi_w is None else pi_w > threshold
    hl, ll = local.frontier_levels(sol, pi_w, threshold)
    if eps_R is None:
        eps_R = (sol.eps[hl[0]] + sol.eps[ll[0]]) / 2
    occ_w = sol.occ / 2
    emp_w = 1 - sol.occ / 2
    o = sel & (occ_w > 1e-9) & (sol.eps < eps_R)
    v = sel & (emp_w > 1e-9) & (sol.eps > eps_R)
    SE = 2 * rho[:, o] @ (occ_w[o] / (eps_R - sol.eps[o]))
    SN = 2 * rho[:, v] @ (emp_w[v] / (sol.eps[v] - eps_R))
    return {"eps_R": float(eps_R), "S_E": SE, "S_N": SN, "S_R": (SE + SN) / 2}


def reactive_orbital(run, A, normal=None):
    """Transformation T (colonnes = nouvelles OA) qui remplace les p de A par (t1, t2, p_n), p_n normale au plan."""
    if normal is None:
        normal, _ = local.plane_normal(run.xyz, run.symbols)
    idx = [k for k in range(len(run.orb_atom)) if run.orb_atom[k] == A and run.orb_type[k] == "p"]
    if len(idx) != 3:
        raise ValueError(f"l'atome {A + 1} n'a pas d'orbitales p")
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    t1 = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(n, t1)
    T = np.eye(len(run.orb_atom))
    T[np.ix_(idx, idx)] = np.column_stack([t1, t2, n])
    return T, idx[2]


def localization_energies(sol, run, atoms=None, normal=None):
    """L⁺, L⁻, L• (eV) des atomes demandés (défaut : atomes lourds ayant des orbitales p). EXPÉRIMENTAL."""
    if atoms is None:
        atoms = [a for a in range(sol.n_atoms) if "p" in [run.orb_type[k] for k in range(len(run.orb_atom)) if run.orb_atom[k] == a]]
    E_mol = float(sol.occ @ sol.eps)
    out = {"experimental": True, "atoms": list(atoms), "L_plus": [], "L_minus": [], "L_rad": []}
    for A in atoms:
        T, drop = reactive_orbital(run, A, normal)
        H, S = T.T @ sol.H @ T, T.T @ sol.S @ T
        Hpp = H[drop, drop]
        keep = [k for k in range(len(H)) if k != drop]
        e = core.solve(H[np.ix_(keep, keep)], S[np.ix_(keep, keep)])[0]
        for key, k in (("L_plus", 2), ("L_minus", 0), ("L_rad", 1)):
            occ = core.occupations(e, sol.n_el - k, None, sol.deg_tol)[0]
            out[key].append(float(occ @ e) + k * Hpp - E_mol)
    for key in ("L_plus", "L_minus", "L_rad"):
        out[key] = np.array(out[key])
    return out

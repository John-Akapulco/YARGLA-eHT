"""Charges et ordres de liaison : Mulliken, Löwdin, indice de Wiberg (base de Löwdin), ordre de Mayer.

  q_mulliken[A] = Σ_i n_i Σ_{μ∈A} C_μi (S C)_μi          populations ; charges nettes Q = Z_A − q
  q_lowdin[A]   = Σ_i n_i Σ_{μ∈A} C̃_μi²                  C̃ = S^{1/2} C
  P̃ = C̃ diag(n) C̃ᵀ ;  P = C diag(n) Cᵀ
  wiberg[A,B]   = Σ_{μ∈A} Σ_{ν∈B} P̃_μν²                  couche fermée ; couche ouverte : 2 Σ (P̃α_μν² + P̃β_μν²)
  mayer[A,B]    = Σ_{μ∈A} Σ_{ν∈B} (PS)_μν (PS)_νμ          couche ouverte : 2 Σ [(PαS)_μν (PαS)_νμ + (PβS)_μν (PβS)_νμ]
Les deux formes coïncident en couche fermée (Pα = Pβ = P/2).
"""
from __future__ import annotations

import numpy as np


def density(C, n):
    return (C * n) @ C.T


def mulliken_pop(sol):
    P = density(sol.C, sol.occ)
    return sol.atom_sum(np.einsum("mn,nm->m", P, sol.S))


def lowdin_pop(sol):
    return sol.atom_sum((sol.Ct ** 2) @ sol.occ)


def lowdin_density(sol, n=None):
    return density(sol.Ct, sol.occ if n is None else n)


def _block_sum(sol, M):
    """Σ_{μ∈A} Σ_{ν∈B} M_μν pour toutes les paires d'atomes."""
    A = np.zeros((sol.n_atoms, len(sol.eps)))
    A[sol.orb_atom, np.arange(len(sol.eps))] = 1.0
    return A @ M @ A.T


def wiberg(sol):
    Pa, Pb = lowdin_density(sol, sol.occ_a), lowdin_density(sol, sol.occ_b)
    W = _block_sum(sol, 2 * (Pa ** 2 + Pb ** 2))
    np.fill_diagonal(W, 0.0)
    return W


def mayer(sol):
    PSa = density(sol.C, sol.occ_a) @ sol.S
    PSb = density(sol.C, sol.occ_b) @ sol.S
    B = _block_sum(sol, 2 * (PSa * PSa.T + PSb * PSb.T))
    np.fill_diagonal(B, 0.0)
    return B


def populations(sol):
    """Dictionnaire des populations, charges, matrices et contrôles internes."""
    qm, ql = mulliken_pop(sol), lowdin_pop(sol)
    Pt = lowdin_density(sol)
    closed = bool(np.all((np.abs(sol.occ) < 1e-9) | (np.abs(sol.occ - 2) < 1e-9)))
    checks = {
        "sum_q_lowdin": {"value": float(ql.sum()), "expected": sol.n_el, "ok": bool(abs(ql.sum() - sol.n_el) < 1e-8)},
        "sum_q_mulliken": {"value": float(qm.sum()), "expected": sol.n_el, "ok": bool(abs(qm.sum() - sol.n_el) < 1e-8)},
        "sum_Q": {"value": float((sol.Z - ql).sum()), "expected": sol.charge, "ok": bool(abs((sol.Z - ql).sum() - sol.charge) < 1e-8)},
        "P_lowdin_symmetric": {"ok": bool(np.allclose(Pt, Pt.T, atol=1e-10))},
        "P2_eq_2P": ({"residual": float(np.abs(Pt @ Pt - 2 * Pt).max()), "ok": bool(np.allclose(Pt @ Pt, 2 * Pt, atol=1e-8))}
                     if closed else {"ok": None, "note": "couche ouverte"}),
    }
    return {"q_mulliken": qm, "Q_mulliken": sol.Z - qm, "q_lowdin": ql, "Q_lowdin": sol.Z - ql, "P_lowdin": Pt,
            "wiberg": wiberg(sol), "mayer": mayer(sol), "checks": checks}

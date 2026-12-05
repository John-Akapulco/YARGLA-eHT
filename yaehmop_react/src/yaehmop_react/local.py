"""Réactivité locale (orbitales frontières, EHT non autocohérente : orbitales gelées).

En EHT, H ne dépend pas de la charge : q(N) − q(N − 1) est exactement la densité de la HO (moyennée sur le niveau
dégénéré, chaque OM perdant 1/g électron) et q(N + 1) − q(N) celle de la BV. D'où, par atome A :

  densité d'une OM i sur A :  Löwdin  ρ_A(i) = Σ_{μ∈A} C̃_μi²            (C̃ = S^{1/2} C)
                              Mulliken ρ_A(i) = Σ_{μ∈A} C_μi (S C)_μi
  f⁻[A] = moyenne de ρ_A sur le niveau HO ; f⁺[A] = idem sur le niveau BV ; f⁰ = (f⁺ + f⁻)/2
  dual[A] = Δf = f⁺ − f⁻ (> 0 : site électrophile ; < 0 : site nucléophile)
  s^±[A] = S f^±, s⁰ = S f⁰ (S = 1/(IP − EA)) ; ω^+[A] = ω f⁺, ω^−[A] = ω f⁻ (ω = μ²/2η, global)
Couche ouverte : niveau HO = niveau BV = SOMO, donc f⁺ = f⁻ (pas de séparation de spin en EHT).

Option π (systèmes plans conjugués) : n = normale au plan moyen des atomes lourds ; poids π d'une OM
w_π(i) = Σ_A (n · c̃_A,p(i))² (base de Löwdin). Une OM est π si w_π > 0,5 ; la HO π est la plus haute OM π occupée,
la BV π la plus basse OM π vide. En EHT, la HO de la pyridine ou de l'acroléine est le doublet n (σ) : l'option π
retrouve les orbitales frontières du Hückel simple.
"""
from __future__ import annotations

import numpy as np

from . import global_cdft


def orbital_densities(sol, mode="lowdin"):
    """ρ[A, i] : densité de chaque OM sur chaque atome (Σ_A ρ[A, i] = 1)."""
    if mode == "lowdin":
        per_ao = sol.Ct ** 2
    elif mode == "mulliken":
        per_ao = sol.C * (sol.S @ sol.C)
    else:
        raise ValueError("mode : « lowdin » ou « mulliken »")
    rho = np.zeros((sol.n_atoms, len(sol.eps)))
    np.add.at(rho, sol.orb_atom, per_ao)
    return rho


def plane_normal(xyz, symbols):
    """Normale au plan moyen des atomes lourds (tous les atomes s'il y en a moins de 3) et écart au plan max (Å)."""
    sel = [i for i, s in enumerate(symbols) if s != "H"]
    if len(sel) < 3:
        sel = list(range(len(symbols)))
    X = np.asarray(xyz)[sel]
    X = X - X.mean(axis=0)
    _, sv, Vt = np.linalg.svd(X)
    n = Vt[-1]
    return n / np.linalg.norm(n), float(np.abs(X @ n).max())


def pi_weights(sol, orb_type, normal):
    """Poids π de chaque OM : Σ_A (n · c̃_A,p)², c̃ en base de Löwdin (orbitales p dans l'ordre px, py, pz)."""
    w = np.zeros(len(sol.eps))
    t = list(orb_type)
    k = 0
    while k < len(t):
        if t[k] == "p":
            w += (normal @ sol.Ct[k:k + 3]) ** 2
            k += 3
        else:
            k += 1
    return w


def frontier_levels(sol, pi_w=None, threshold=0.5):
    """Indices des OM des niveaux HO et BV (option π : parmi les OM de poids π > threshold)."""
    f = sol.front
    if pi_w is None:
        return f.homo_level, f.lumo_level
    pi = pi_w > threshold
    occ = [i for i in range(len(sol.eps)) if pi[i] and sol.occ[i] > 1e-9]
    emp = [i for i in range(len(sol.eps)) if pi[i] and sol.occ[i] < 2 - 1e-9]
    if not occ or not emp:
        raise ValueError("pas d'OM π occupée ou vide : molécule non plane ou sans système π")
    h, l = max(occ), min(emp)
    lev = lambda r: [i for i in range(len(sol.eps)) if pi[i] and abs(sol.eps[i] - sol.eps[r]) < sol.deg_tol]
    return lev(h), lev(l)


def fukui(sol, mode="lowdin", pi_w=None):
    rho = orbital_densities(sol, mode)
    hl, ll = frontier_levels(sol, pi_w)
    fm = rho[:, hl].mean(axis=1)
    fp = rho[:, ll].mean(axis=1)
    return {"f_minus": fm, "f_plus": fp, "f_zero": (fp + fm) / 2, "dual": fp - fm, "homo_level": hl, "lumo_level": ll}


def local_reactivity(sol, mode="lowdin", pi=False, xyz=None, symbols=None, orb_type=None, eta="half"):
    """f^±, f⁰, Δf (Löwdin et Mulliken), s^±, s⁰, ω^± ; option π pour les molécules planes."""
    out = {"mode": mode, "pi": pi}
    pw = None
    if pi:
        n, dev = plane_normal(xyz, symbols)
        pw = pi_weights(sol, orb_type, n)
        out.update(normal=n, plane_deviation=dev, pi_weight=pw)
    for m in ("lowdin", "mulliken"):
        out[m] = fukui(sol, m, pw)
    main = out[mode]
    out.update({k: main[k] for k in ("f_minus", "f_plus", "f_zero", "dual")})
    hl, ll = main["homo_level"], main["lumo_level"]
    g = global_cdft.cdft(sol.eps[hl[0]], sol.eps[ll[0]], eta)
    out["global_frontier"] = g
    S, w = g["S"], g["omega"]
    for k, f in (("s_minus", main["f_minus"]), ("s_plus", main["f_plus"]), ("s_zero", main["f_zero"])):
        out[k] = S * f if S is not None else None
    out["omega_plus"] = w * main["f_plus"] if w is not None else None
    out["omega_minus"] = w * main["f_minus"] if w is not None else None
    out["checks"] = {f"sum_{k}_{m}": {"value": float(out[m][k].sum()), "ok": bool(abs(out[m][k].sum() - 1) < 1e-8)}
                     for m in ("lowdin", "mulliken") for k in ("f_minus", "f_plus")}
    return out


def from_run(sol, run, **kw):
    return local_reactivity(sol, xyz=run.xyz, symbols=run.symbols, orb_type=run.orb_type, **kw)

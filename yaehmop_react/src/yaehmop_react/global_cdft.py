"""Réactivité globale (DFT conceptuelle, théorème de Koopmans), énergies en eV.

  IP = −ε_HO, EA = −ε_BV ; χ = (IP + EA)/2 ; μ = −χ
  η  = (IP − EA)/2 (Parr–Pearson, défaut) ou IP − EA (option eta="full")
  S  = 1/(2η) avec η = (IP − EA)/2, ou 1/η avec η = IP − EA : dans les deux cas S = 1/(IP − EA)
  ω  = μ²/(2η) (Parr), avec le η de la convention choisie (le facteur 2 diffère selon les auteurs : docs/formulas.md)
  ω⁺ = (IP + 3 EA)²/(16 (IP − EA)) ; ω⁻ = (3 IP + EA)²/(16 (IP − EA)) (Gázquez, Cedillo, Vela 2007)
  ΔN_max = −μ/η ; gap = IP − EA
  Transfert entre A et B : ΔN_AB = (μ_B − μ_A)/(η_A + η_B) (> 0 : A reçoit des électrons)
  Nucléophilie (Domingo) : N = ε_HO − ε_HO(référence), référence à donner (ref_homo, en eV ; TCE en général).
EHT non autocohérente : les énergies de N ± 1 électrons à orbitales gelées redonnent exactement Koopmans.
"""
from __future__ import annotations


def cdft(e_homo, e_lumo, eta="half", ref_homo=None):
    """Descripteurs globaux à partir des énergies de la HO et de la BV (eV)."""
    IP, EA = -e_homo, -e_lumo
    gap = IP - EA
    chi = (IP + EA) / 2
    mu = -chi
    et = gap / 2 if eta == "half" else gap if eta == "full" else None
    if et is None:
        raise ValueError("eta : « half » ((IP − EA)/2) ou « full » (IP − EA)")
    ok = gap > 1e-9
    d = {"IP": IP, "EA": EA, "gap": gap, "chi": chi, "mu": mu, "eta": et, "eta_convention": eta,
         "S": 1 / gap if ok else None,
         "omega": mu ** 2 / (2 * et) if ok else None,
         "omega_plus": (IP + 3 * EA) ** 2 / (16 * gap) if ok else None,
         "omega_minus": (3 * IP + EA) ** 2 / (16 * gap) if ok else None,
         "Delta_N_max": -mu / et if ok else None,
         "nucleophilicity": (e_homo - ref_homo) if ref_homo is not None else None}
    if not ok:
        d["note"] = "écart HO–BV nul (couche ouverte ou niveau dégénéré partiellement rempli) : S, ω, ΔN_max non définis"
    return d


def from_solution(sol, eta="half", ref_homo=None):
    f = sol.front
    if f.homo is None or f.lumo is None:
        raise ValueError("HO ou BV absente")
    return cdft(sol.eps[f.homo], sol.eps[f.lumo], eta, ref_homo)


def charge_transfer(a, b):
    """ΔN_AB = (μ_B − μ_A)/(η_A + η_B) : électrons reçus par A de B (dictionnaires de cdft, même convention de η)."""
    if a["eta_convention"] != b["eta_convention"]:
        raise ValueError("conventions de η différentes")
    return (b["mu"] - a["mu"]) / (a["eta"] + b["eta"])

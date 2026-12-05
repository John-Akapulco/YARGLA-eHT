"""Solides (EHTB) : H(k), S(k) de bind, occupations avec poids des points k, charges de Löwdin et de Mulliken,
bords de bandes, indices de Fukui par fenêtres de PDOS, mollesse locale au niveau de Fermi.

Entrée bind : écrite par scripts/poscar2bind.py (maille, voisins, maillage k réduit par renversement du temps), avec
« Dump Hamil » et « Dump Overlap ». H(k) et S(k) sont relus des fichiers binaires (io.read_dump : partie réelle dans
le triangle supérieur, imaginaire dans l'inférieur). La convention de signe de la partie imaginaire est sans effet
ici : remplacer H(k), S(k) par leurs conjugués donne les mêmes ε et les mêmes |C̃|², donc les mêmes populations ;
la lecture est validée en retrouvant les énergies de bind à chaque point k.

Formules (poids w_k normalisés, Σ w_k = 1 ; ρ_A(k, i) = Σ_{μ∈A} |C̃_μi(k)|², C̃ = S(k)^{1/2} C) :
  occupations : remplissage par énergie croissante de tous les états (k, i), 2 w_k électrons chacun, jusqu'à N par
                maille ; états dégénérés (< deg_tol) au niveau de Fermi : partage égal (comme bind)
  q_A (Löwdin) = Σ_k w_k Σ_i n_ki ρ_A(k, i) ; Mulliken : Re Σ_k w_k Σ_i n_ki Σ_{μ∈A} C*_μi (S C)_μi
  isolant : VBM = plus haute énergie occupée, CBM = plus basse vide, gap = CBM − VBM
     f⁻_A = Σ_{ε∈[VBM−w, VBM]} w_k ρ_A / Σ_{ε∈[VBM−w, VBM]} w_k ; f⁺_A idem dans [CBM, CBM + w] (w = 0,2 eV)
  métal (état partiellement occupé, ou gap < 1e-3 eV) : élargissement gaussien σ (0,1 eV) autour de E_F
     LDOS_A(E_F) = 2 Σ_k w_k Σ_i ρ_A(k, i) g_σ(ε_ki − E_F) (états/eV/maille, deux spins), DOS = Σ_A LDOS_A
     mollesse locale s_A = LDOS_A(E_F) ; mollesse globale S = DOS(E_F) ; f⁰_A = LDOS_A/DOS (Σ_A f⁰ = 1)
  (La spécification écrit s_A ≈ LDOS_A/DOS : c'est f⁰ ; s_A = S f⁰ = LDOS_A garde l'unité d'une mollesse, eV⁻¹.)
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import core, io

POSCAR2BIND = io.REPO / "scripts" / "poscar2bind.py"


@dataclass
class CrystalRun:
    symbols: list
    orb_atom: np.ndarray
    orb_label: list
    Z: np.ndarray
    n_electrons: float
    kpoints: np.ndarray               # coordonnées réduites
    weights: np.ndarray               # normalisés
    H: list
    S: list
    energies_bind: list               # par point k (6 chiffres significatifs)
    fermi_bind: float | None
    charges_bind: np.ndarray | None   # AVERAGE NET CHARGES (Mulliken)
    files: dict = field(default_factory=dict)

    @property
    def n_atoms(self):
        return len(self.symbols)


def parse_crystal_output(out):
    txt = Path(out).read_text()
    d = io.parse_output(out)
    ks, ws, en = [], [], []
    for blk in re.split(r"^;\*\*\*& Kpoint: ", txt, flags=re.M)[1:]:
        m = re.match(r"\d+ \(\s*(\S+)\s+(\S+)\s+(\S+)\)\s+Weight:\s+(\S+)", blk)
        ks.append([float(m.group(i)) for i in (1, 2, 3)])
        ws.append(float(m.group(4)))
        en.append(np.array([float(e) for e in re.findall(r"^\d+:--->\s+(\S+)\s+\[", blk.split("Total_Energy")[0], re.M)]))
    fe = re.search(r"#Fermi_Energy:\s+(\S+)", txt)
    ch = re.search(r"# AVERAGE NET CHARGES\n(.*?)\nThere are", txt, re.S)
    w = np.array(ws)
    return d, np.array(ks), w / w.sum(), en, (float(fe.group(1)) if fe else None), \
        (np.array([float(l.split()[-1]) for l in ch.group(1).strip().splitlines()]) if ch else None)


def run_crystal(structure, kmesh=(6, 6, 6), charge=0, workdir=None, keep=False, extra_args=()) -> CrystalRun:
    """Écrit l'entrée bind avec poscar2bind.py (POSCAR, CIF… lu par ASE), lance bind, relit H(k), S(k)."""
    structure = Path(structure).resolve()
    tmp = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="yaehmop_react_solid_"))
    tmp.mkdir(parents=True, exist_ok=True)
    inp = tmp / f"{structure.stem}.bind"
    for suffix in (".HAM", ".OV"):
        (tmp / f"{inp.name}{suffix}").unlink(missing_ok=True)
    cmd = [sys.executable, str(POSCAR2BIND), str(structure), "-o", str(inp), "--kmesh", *map(str, kmesh),
           "--no-band", "--no-coop", "--pdos", "none", "--charge", str(charge),
           "--extra", "Dump Hamil", "--extra", "Dump Overlap", *extra_args]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"poscar2bind a échoué : {r.stderr[-500:]}")
    r = subprocess.run([str(io.find_bind()), inp.name], cwd=tmp, capture_output=True, text=True)
    out = tmp / f"{inp.name}.out"
    if r.returncode or not out.exists():
        raise RuntimeError(f"bind a échoué ({r.returncode}) : {r.stderr[-500:]}")
    d, ks, w, en, ef, ch = parse_crystal_output(out)
    Z = np.array([d["valence"][s] for s in d["symbols"]], float)
    # N = Σ Z − charge : pour un métal, bind écrit « There are a total of 3.000085 electrons » (somme en simple
    # précision des occupations) et ses charges moyennes ne sont neutres qu'à ~1e-4 près
    run = CrystalRun(symbols=d["symbols"], orb_atom=d["orb_atom"], orb_label=d["orb_label"],
                     Z=Z, n_electrons=float(Z.sum() - charge),
                     kpoints=ks, weights=w, H=io.read_dump(tmp / f"{inp.name}.HAM"), S=io.read_dump(tmp / f"{inp.name}.OV"),
                     energies_bind=en, fermi_bind=ef, charges_bind=ch, files={"input": inp, "output": out})
    if len(run.H) != len(ks):
        raise RuntimeError(f"{len(run.H)} matrices H(k) pour {len(ks)} points k")
    if not keep and not workdir:
        shutil.rmtree(tmp, ignore_errors=True)
    return run


@dataclass
class CrystalSolution:
    eps: np.ndarray            # (nk, n)
    occ: np.ndarray            # (nk, n) électrons par état (0..2)
    rho_lowdin: np.ndarray     # (nk, n_atoms, n)
    rho_mulliken: np.ndarray
    weights: np.ndarray
    E_F: float
    VBM: float | None
    CBM: float | None
    metal: bool


def fill(eps, w, n_el, deg_tol=core.DEG_TOL):
    """Occupations (0..2) de tous les états (k, i) : remplissage par énergie croissante, 2 w_k électrons par état."""
    nk, n = eps.shape
    flat = eps.ravel()
    order = np.argsort(flat, kind="stable")
    cap = 2 * np.repeat(w, n)
    occ = np.zeros(nk * n)
    left = float(n_el)
    i = 0
    while i < len(order) and left > 1e-12:
        j = i + 1
        while j < len(order) and flat[order[j]] - flat[order[i]] < deg_tol:
            j += 1
        g = order[i:j]
        c = cap[g].sum()
        frac = min(1.0, left / c)
        occ[g] = 2 * frac
        left -= frac * c
        i = j
    if left > 1e-9:
        raise ValueError("trop d'électrons pour la base")
    return occ.reshape(nk, n)


def solve(run: CrystalRun, deg_tol=core.DEG_TOL) -> CrystalSolution:
    nk, n = len(run.H), len(run.H[0])
    eps = np.zeros((nk, n))
    rl = np.zeros((nk, run.n_atoms, n))
    rm = np.zeros((nk, run.n_atoms, n))
    A = np.zeros((run.n_atoms, n))
    A[run.orb_atom, np.arange(n)] = 1
    for k in range(nk):
        e, C = core.solve(run.H[k], run.S[k])
        Sh, _ = core.sqrt_overlap(run.S[k])
        Ct = Sh @ C
        eps[k] = e
        rl[k] = A @ np.abs(Ct) ** 2
        rm[k] = A @ np.real(C.conj() * (run.S[k] @ C))
    occ = fill(eps, run.weights, run.n_electrons, deg_tol)
    occd = occ > 1e-9
    E_F = float(eps[occd].max())
    partial = np.any((occ > 1e-9) & (occ < 2 - 1e-9))
    VBM = E_F
    CBM = float(eps[~occd].min()) if np.any(~occd) else None
    metal = bool(partial or CBM is None or CBM - VBM < 1e-3)
    return CrystalSolution(eps=eps, occ=occ, rho_lowdin=rl, rho_mulliken=rm, weights=run.weights, E_F=E_F,
                           VBM=None if metal else VBM, CBM=None if metal else CBM, metal=metal)


def charges(run, sol, mode="lowdin"):
    rho = sol.rho_lowdin if mode == "lowdin" else sol.rho_mulliken
    q = np.einsum("k,ki,kai->a", sol.weights, sol.occ, rho)
    return run.Z - q


def window_weights(sol, lo, hi, mode="lowdin"):
    rho = sol.rho_lowdin if mode == "lowdin" else sol.rho_mulliken
    m = (sol.eps >= lo - 1e-9) & (sol.eps <= hi + 1e-9)
    wk = sol.weights[:, None] * m
    tot = wk.sum()
    return np.einsum("ki,kai->a", wk, rho) / tot


def ldos_at(sol, E, sigma=0.1, mode="lowdin"):
    """LDOS_A(E) en états/eV/maille (deux spins), élargissement gaussien σ."""
    rho = sol.rho_lowdin if mode == "lowdin" else sol.rho_mulliken
    g = np.exp(-0.5 * ((sol.eps - E) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))
    return 2 * np.einsum("k,ki,kai->a", sol.weights, g, rho)


def reactivity(run: CrystalRun, w=0.2, sigma=0.1, mode="lowdin", deg_tol=core.DEG_TOL):
    """Charges, bords de bandes, f± (isolant) ou s, S, f⁰ au niveau de Fermi (métal), contrôles."""
    sol = solve(run, deg_tol)
    Ql, Qm = charges(run, sol, "lowdin"), charges(run, sol, "mulliken")
    out = {"metal": sol.metal, "E_F": sol.E_F, "VBM": sol.VBM, "CBM": sol.CBM,
           "gap": None if sol.metal else sol.CBM - sol.VBM, "Q_lowdin": Ql, "Q_mulliken": Qm, "window_eV": w,
           "sigma_eV": sigma, "mode": mode}
    if sol.metal:
        L = ldos_at(sol, sol.E_F, sigma, mode)
        out.update(DOS_EF=float(L.sum()), S=float(L.sum()), s_local=L, f_zero=L / L.sum())
    else:
        fm = window_weights(sol, sol.VBM - w, sol.VBM, mode)
        fp = window_weights(sol, sol.CBM, sol.CBM + w, mode)
        out.update(f_minus=fm, f_plus=fp, f_zero=(fm + fp) / 2, dual=fp - fm)
    # contrôles : neutralité, ε et charges de Mulliken de bind
    dev = max(float(np.abs(np.sort(sol.eps[k]) - eb).max() / max(1.0, np.abs(eb).max()))
              for k, eb in enumerate(run.energies_bind))
    checks = {"neutrality_lowdin": {"value": float(Ql.sum()), "ok": bool(abs(Ql.sum()) < 1e-8)},
              "neutrality_mulliken": {"value": float(Qm.sum()), "ok": bool(abs(Qm.sum()) < 1e-8)},
              "eps_vs_bind_rel": {"value": dev, "ok": dev < 1e-5}}
    if run.charges_bind is not None:
        dq = float(np.abs(Qm - run.charges_bind).max())
        tol = 2e-4 if sol.metal else 2e-6           # métal : électrons comptés par bind en simple précision
        checks["mulliken_vs_bind"] = {"value": dq, "ok": dq < tol}
    if run.fermi_bind is not None:
        checks["fermi_vs_bind"] = {"value": sol.E_F - run.fermi_bind, "ok": abs(sol.E_F - run.fermi_bind) < 1e-4}
    for k in ("f_minus", "f_plus", "f_zero"):
        if k in out:
            checks[f"sum_{k}"] = {"value": float(out[k].sum()), "ok": bool(abs(out[k].sum() - 1) < 1e-8)}
    out["checks"] = checks
    return out, sol

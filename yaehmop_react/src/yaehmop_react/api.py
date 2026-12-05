"""API : run_react(...) -> ReactResult (tableaux par atome, par liaison, bloc global CDFT ; JSON, CSV)."""
from __future__ import annotations

import csv
import io as _io
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import core, global_cdft, io, local, population, response

COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
       "Br": 1.20, "I": 1.39}
ATOM_COLS = ["Q_mulliken", "Q_lowdin", "f_minus", "f_plus", "f_zero", "dual", "s_minus", "s_plus", "s_zero",
             "omega_minus", "omega_plus", "S_E", "S_N", "S_R", "pol_self", "L_plus", "L_minus", "L_rad"]


def bonds_from_geometry(symbols, xyz, scale=1.25):
    """Paires liées : d < 1,25 × (somme des rayons covalents)."""
    out = []
    for i in range(len(symbols)):
        for j in range(i + 1, len(symbols)):
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            if d < scale * (COV.get(symbols[i], 1.2) + COV.get(symbols[j], 1.2)):
                out.append((i, j, d))
    return out


def _home(p):
    """Chemin avec ~ à la place du dossier personnel (sorties partageables)."""
    p, h = str(p), str(Path.home())
    return "~" + p[len(h):] if p.startswith(h) else p


def _jsonable(x):
    if isinstance(x, np.ndarray):
        return [_jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else round(float(x), 6)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    return x


@dataclass
class ReactResult:
    title: str
    symbols: list
    xyz: np.ndarray
    options: dict
    energies: np.ndarray                  # ε (eV)
    occupations: np.ndarray
    homo_level: list
    lumo_level: list
    global_: dict                         # bloc CDFT
    atoms: dict                           # colonne → tableau par atome
    bonds: list                           # dictionnaires (i, j, d, wiberg, mayer)
    polarizability: np.ndarray | None
    checks: dict
    extra: dict = field(default_factory=dict)

    def labels(self):
        return [f"{s}{i + 1}" for i, s in enumerate(self.symbols)]

    def to_dict(self):
        return _jsonable({"title": self.title, "options": self.options,
                          "geometry": [[s, *np.round(x, 6)] for s, x in zip(self.symbols, self.xyz)],
                          "atoms": [{"label": l, **{k: (v[i] if v is not None else None) for k, v in self.atoms.items()}}
                                    for i, l in enumerate(self.labels())],
                          "bonds": self.bonds, "global": self.global_,
                          "orbitals": {"energies_eV": self.energies, "occupations": self.occupations,
                                       "homo_level": [i + 1 for i in self.homo_level],
                                       "lumo_level": [i + 1 for i in self.lumo_level]},
                          "polarizability": self.polarizability, "checks": self.checks, **self.extra})

    def to_json(self, path=None):
        s = json.dumps(self.to_dict(), indent=1, ensure_ascii=False)
        if path:
            Path(path).write_text(s, encoding="utf-8")
        return s

    def to_csv(self, path=None):
        buf = _io.StringIO()
        w = csv.writer(buf)
        cols = [c for c in ATOM_COLS if self.atoms.get(c) is not None]
        w.writerow(["atom"] + cols)
        for i, l in enumerate(self.labels()):
            w.writerow([l] + ["" if not np.isfinite(self.atoms[c][i]) else f"{self.atoms[c][i]:.6f}" for c in cols])
        if path:
            Path(path).write_text(buf.getvalue(), encoding="utf-8")
        return buf.getvalue()

    def table(self, cols=("Q_mulliken", "Q_lowdin", "f_minus", "f_plus", "f_zero", "dual", "s_minus", "s_plus",
                          "omega_minus", "omega_plus")):
        cols = [c for c in cols if self.atoms.get(c) is not None]
        L = ["Par atome :", "atome  " + "".join(f"{c:>12s}" for c in cols)]
        for i, l in enumerate(self.labels()):
            L.append(f"{l:6s} " + "".join(f"{round(float(self.atoms[c][i]), 4) + 0.0:12.4f}"
                                          if np.isfinite(self.atoms[c][i]) else f"{'—':>12s}" for c in cols))
        L += ["", "Par liaison :", f"{'liaison':10s}{'d (Å)':>8s}{'Wiberg':>9s}{'Mayer':>9s}"]
        for b in self.bonds:
            L.append(f"{b['bond']:10s}{b['d']:8.2f}{b['wiberg']:9.3f}{b['mayer']:9.3f}")
        g = self.global_
        L += ["", f"Global (eV ; η convention {g['eta_convention']}) :"]
        for k in ("IP", "EA", "gap", "chi", "mu", "eta", "S", "omega", "omega_plus", "omega_minus", "Delta_N_max", "nucleophilicity"):
            if g.get(k) is not None:
                L.append(f"  {k:12s} {g[k]:10.4f}")
        if g.get("note"):
            L.append("  " + g["note"])
        bad = [k for k, v in self.checks.items() if v.get("ok") is False]
        L += ["", "Contrôles : " + ("tous satisfaits" if not bad else "ÉCHEC " + ", ".join(bad))]
        return "\n".join(L)


def run_react(structure=None, charge=None, spin=None, mode="lowdin", pi=False, eta="half", ref_homo=None, eps_R=None,
              polarizability="lowdin", localization=False, deg_tol=core.DEG_TOL, title=None, smiles=None,
              cross_check_rdkit=False) -> ReactResult:
    """Calcul bind + tous les descripteurs.

    structure : fichier xyz, ou (symboles, coordonnées en Å). pi : orbitales frontières π (molécules planes).
    polarizability : lowdin | hii | full_response | None. localization : False, True (atomes lourds avec p) ou liste
    d'atomes (indices à partir de 1). EXPÉRIMENTAL pour L±•.
    smiles : à la place de structure, géométrie RDKit (ETKDG + MMFF94) ; charge par défaut = charge formelle.
    cross_check_rdkit : compare H, S, ε et charges de bind à ceux de rdEHTTools (contrôle « rdkit_vs_bind »)."""
    warnings = []
    if (structure is None) == (smiles is None):
        raise ValueError("donner structure ou smiles (un seul des deux)")
    if smiles is not None:
        from . import rdkit_tools
        sym, xyz, q, warnings = rdkit_tools.geometry_from_smiles(smiles)
        if charge is not None and charge != q:
            raise ValueError(f"charge {charge} différente de la charge formelle du SMILES ({q})")
        charge, structure = q, (sym, xyz)
        title = title or smiles
    charge = 0 if charge is None else charge
    run = io.run_molecule(structure, charge=charge)
    sol = core.from_run(run, spin=spin, deg_tol=deg_tol)
    pop = population.populations(sol)
    loc = local.from_run(sol, run, mode=mode, pi=pi, eta=eta)
    hl, ll = loc[mode]["homo_level"], loc[mode]["lumo_level"]
    g = global_cdft.cdft(sol.eps[hl[0]], sol.eps[ll[0]], eta, ref_homo)
    sd = response.superdelocalizability(sol, eps_R, loc.get("pi_weight"))
    atoms = {"Q_mulliken": pop["Q_mulliken"], "Q_lowdin": pop["Q_lowdin"],
             **{k: loc[k] for k in ("f_minus", "f_plus", "f_zero", "dual", "s_minus", "s_plus", "s_zero",
                                    "omega_minus", "omega_plus")},
             "S_E": sd["S_E"], "S_N": sd["S_N"], "S_R": sd["S_R"]}
    P = None
    if polarizability:
        P = response.polarizabilities(sol, polarizability)
        atoms["pol_self"] = np.diag(P).copy()
    extra = {"superdelocalizability_eps_R": sd["eps_R"]}
    if localization:
        at = None if localization is True else [a - 1 for a in localization]
        Ld = response.localization_energies(sol, run, at)
        for k in ("L_plus", "L_minus", "L_rad"):
            col = np.full(sol.n_atoms, np.nan)
            col[Ld["atoms"]] = Ld[k]
            atoms[k] = col
        extra["localization_note"] = "EXPÉRIMENTAL : orbitale p normale au plan retirée, géométrie figée"
    if pi:
        extra["pi"] = {"plane_deviation_A": loc["plane_deviation"], "pi_weight": loc["pi_weight"]}
    bonds = [{"bond": f"{run.symbols[i]}{i + 1}–{run.symbols[j]}{j + 1}", "i": i + 1, "j": j + 1, "d": round(d, 2),
              "wiberg": float(pop["wiberg"][i, j]), "mayer": float(pop["mayer"][i, j])}
             for i, j, d in bonds_from_geometry(run.symbols, run.xyz)]
    dev, ok = core.compare_with_bind(sol.eps, run)
    checks = {**pop["checks"], **loc["checks"], "eps_vs_bind": {"max_dev_eV": dev, "ok": ok}}
    if run.mulliken_bind is not None and (not sol.front.open_shell or deg_tol <= 1e-6):   # bind : DEGEN_TOL 1e-6
        dq = float(np.abs(pop["Q_mulliken"] - run.mulliken_bind).max())
        checks["mulliken_vs_bind"] = {"max_dev": dq, "ok": dq < 2e-6}
    if cross_check_rdkit:
        from . import rdkit_tools
        c = rdkit_tools.cross_check(run)
        checks["rdkit_vs_bind"] = {**c, "ok": c["dH"] < 1e-10 and c["dS"] < 1e-10 and c["deps"] < 1e-6}
    if warnings:
        extra["warnings"] = list(warnings)
    opts = {"charge": charge, "spin": spin, "mode": mode, "pi": pi, "eta": eta, "ref_homo": ref_homo, "eps_R": eps_R,
            "polarizability": polarizability, "localization": localization, "deg_tol": deg_tol, "smiles": smiles,
            "bind": _home(io.find_bind()), "parms": _home(io.find_parms())}
    name = title or (Path(structure).stem if isinstance(structure, (str, Path)) else "molecule")
    return ReactResult(title=name, symbols=run.symbols, xyz=run.xyz, options=opts, energies=sol.eps,
                       occupations=sol.occ, homo_level=hl, lumo_level=ll, global_=g, atoms=atoms, bonds=bonds,
                       polarizability=P, checks=checks, extra=extra)

"""Entrées-sorties : lancer bind (YAeHMOP) et relire H, S, énergies, électrons, table des orbitales.

bind est appelé tel quel (son code C n'est pas modifié). Pour une molécule, on écrit une entrée « Molecular » avec :
  * Print : orbital mapping (table orbitale → atome), orbital energies ;
  * Dump Hamil, Dump Overlap : fichiers binaires <entrée>.HAM et <entrée>.OV.
Format des fichiers binaires (tightbind/kpoints.c, genutil.c:dump_hermetian_mat) : int32 nombre de points k, int32
nombre d'orbitales n, puis pour chaque point k une matrice n×n de float64 (ordre C) qui contient la partie réelle dans
le triangle supérieur (diagonale comprise) et la partie imaginaire dans le triangle inférieur strict (convention de
stockage hermitien de bind). Pour une molécule (un seul point, Γ), le triangle inférieur est nul. Voir NOTES.md.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

PKG = Path(__file__).resolve().parent
REPO = PKG.parent.parent.parent                    # YARGLA-eHT/
DEFAULT_BIND = Path.home() / "codes" / "yaehmop" / "tightbind" / "build" / "bind"
ANG = {"s": 1, "p": 3, "d": 5, "f": 7}


def find_bind() -> Path:
    """Chemin de bind : $EHT_BIND, ~/codes/yaehmop/tightbind/build/bind, ou le PATH."""
    for c in (os.environ.get("EHT_BIND"), str(DEFAULT_BIND), shutil.which("bind")):
        if c and Path(c).is_file() and os.access(c, os.X_OK):
            return Path(c)
    raise FileNotFoundError("bind (YAeHMOP) introuvable : définir EHT_BIND")


def find_parms() -> Path:
    """eht_parms.dat : $YAEHMOP_PARMS, sinon à côté des sources de bind."""
    for c in (os.environ.get("YAEHMOP_PARMS"), str(find_bind().parent.parent / "eht_parms.dat")):
        if c and Path(c).is_file():
            return Path(c)
    raise FileNotFoundError("eht_parms.dat introuvable : définir YAEHMOP_PARMS")


def valence_electrons(parms: Path | None = None) -> dict:
    """Électrons de valence par élément (colonne Nvalen de la première ligne de l'élément dans eht_parms.dat)."""
    out = {}
    for line in Path(parms or find_parms()).read_text().splitlines():
        if not line.strip() or line.startswith(";"):
            continue
        w = line.split()
        out.setdefault(w[0].capitalize(), int(w[2]))
    return out


def read_xyz(path) -> tuple[list, np.ndarray]:
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    sym, xyz = [], []
    for ln in lines[2:2 + n]:
        w = ln.split()
        sym.append(w[0].capitalize())
        xyz.append([float(v) for v in w[1:4]])
    return sym, np.array(xyz)


def molecular_input(symbols, xyz, charge=0, title="molecule", extra_print=()) -> str:
    """Entrée bind « Molecular » avec la table des orbitales, les énergies et les vidages binaires de H et S."""
    ve = valence_electrons()
    n_el = sum(ve[s] for s in symbols) - charge
    geo = "\n".join(f"{i + 1:4d} {s:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for i, (s, (x, y, z)) in enumerate(zip(symbols, xyz)))
    prints = "\n".join(("orbital mapping", "orbital energies") + tuple(extra_print))
    return (f"{title}\n; écrit par yaehmop_react\n\nMolecular\n\nGeometry\n{len(symbols)}\n{geo}\n\n"
            f"Electrons\n{n_el}\n\nAverage Properties\n\nPrint\n{prints}\nEnd_Print\n\nDump Hamil\nDump Overlap\n")


def read_dump(path) -> list:
    """Matrices H(k) ou S(k) d'un fichier .HAM / .OV de bind : liste de matrices hermitiennes complètes."""
    b = Path(path).read_bytes()
    nk, n = (int(v) for v in np.frombuffer(b[:8], dtype=np.int32))
    raw = np.frombuffer(b[8:8 + nk * n * n * 8], dtype=np.float64).reshape(nk, n, n)
    mats = []
    for M in raw:
        re_ = np.triu(M)
        re_ = re_ + np.triu(re_, 1).T
        im = np.tril(M, -1)                       # partie imaginaire : triangle inférieur strict
        im = im - im.T                            # matrice antisymétrique : H = Re + i Im hermitienne
        mats.append(re_ if not np.any(im) else re_ + 1j * (-im))
    return mats


def orb_kind(label: str) -> str:
    """« 2px » → p ; « 3dx2y2 », « 3z2 » (dz², bind écrit « 3z2 ») → d ; « 4fxyz » → f."""
    body = label.lstrip("0123456789")
    if body.startswith("s"):
        return "s"
    if body.startswith("p"):
        return "p"
    if body.startswith("d") or body.startswith("z2"):
        return "d"
    return "f"


@dataclass
class BindRun:
    """Données d'un calcul bind relues par yaehmop_react."""
    symbols: list                     # élément de chaque atome
    xyz: np.ndarray | None
    n_electrons: float
    charge: int
    valence: dict                     # électrons de valence par élément
    orb_atom: np.ndarray              # atome (indice à partir de 0) de chaque orbitale
    orb_label: list                   # « 2s », « 2px »… de chaque orbitale
    H: list                           # matrices H(k) (une seule pour une molécule)
    S: list
    energies_bind: np.ndarray         # énergies imprimées par bind (eV), ordre croissant
    total_energy_bind: float | None
    mulliken_bind: np.ndarray | None  # charges nettes imprimées par bind (si « net charges » demandé)
    workdir: Path | None = None
    files: dict = field(default_factory=dict)

    @property
    def n_atoms(self):
        return len(self.symbols)

    @property
    def orb_type(self):
        """Type de chaque orbitale : « s », « p », « d » ou « f » (étiquettes 2s, 2px, 3dx2y2, 3z2…)."""
        return [orb_kind(l) for l in self.orb_label]

    @property
    def Z(self):
        return np.array([self.valence[s] for s in self.symbols], dtype=float)


def parse_output(out_path) -> dict:
    """Lit la sortie texte de bind : atomes, électrons, table des orbitales, énergies, charges nettes."""
    txt = Path(out_path).read_text()
    d = {}
    m = re.search(r"# NUMBER OF ATOMS:\s*\n\s*(\d+)\s*\n# ATOMIC POSITIONS\n(.*?)\n\n", txt, re.S)
    rows = [ln.split() for ln in m.group(2).strip().splitlines()]
    d["symbols"] = [r[1].capitalize() for r in rows if r[1] != "&"]
    d["xyz"] = np.array([[float(v) for v in r[2:5]] for r in rows if r[1] != "&"])
    d["valence"] = {a.capitalize(): int(v) for a, v in re.findall(r"ATOM: (\w+)\s+Atomic number: \d+\s+# Valence Electrons: (\d+)", txt)}
    # table des orbitales : lignes « i  X( a) 2px » consécutives après « ; Orbital Mapping »
    # (bind peut écrire juste après une ligne « ; >>>>> The HOMO was found to be 2-fold degenerate. »)
    orb_atom, orb_label = [], []
    for ln in txt.split("; Orbital Mapping\n", 1)[1].splitlines():
        mm = re.match(r"\s*\d+\s+(\w+)\(\s*(\d+)\)\s+(\S+)\s*$", ln)
        if not mm:
            break
        orb_atom.append(int(mm.group(2)) - 1)
        orb_label.append(mm.group(3))
    d["orb_atom"], d["orb_label"] = np.array(orb_atom), orb_label
    en = re.findall(r"^\d+:--->\s+(\S+)\s+\[([\d.]+) Electrons\]", txt, re.M)
    d["energies"] = np.array([float(e) for e, _ in en])
    d["occ_bind"] = np.array([float(o) for _, o in en])
    te = re.search(r"Total_Energy:\s+(\S+)", txt)
    d["total_energy"] = float(te.group(1)) if te else None
    ne = re.search(r"There are a total of ([\d.]+) electrons", txt)
    d["n_electrons"] = float(ne.group(1)) if ne else float(d["occ_bind"].sum())
    ch = re.search(r"Net Atomic Charges for.*?\n(.*?)\n;\s+Total Charge", txt, re.S)
    d["mulliken"] = np.array([float(ln.split()[-1]) for ln in ch.group(1).strip().splitlines()]) if ch else None
    # énergies à 6 décimales : courbe de la DOS totale (« Average Properties ») ; bind y regroupe les niveaux
    # dégénérés (poids = nombre de niveaux) et y écrit des énergies stockées en simple précision (bind.h : float *energy)
    dos = re.search(r"### TOTAL DENSITY OF STATES.*?#BEGIN CURVE\n(.*?)#END CURVE", txt, re.S)
    if dos:
        ev = []
        for ln in dos.group(1).strip().splitlines():
            w, e = (float(v) for v in ln.split()[:2])
            ev += [e] * int(round(w))
        d["energies_dos"] = np.array(ev)
    return d


def run_molecule(structure, charge: int = 0, workdir=None, keep=False, extra_print=("net charges",)) -> BindRun:
    """Calcul bind d'une molécule (fichier xyz, ou liste (symboles, coordonnées)) ; renvoie H, S et les données."""
    if isinstance(structure, (str, Path)):
        symbols, xyz = read_xyz(structure)
        title = Path(structure).stem
    else:
        symbols, xyz = structure
        xyz = np.asarray(xyz, dtype=float)
        title = "molecule"
    tmp = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="yaehmop_react_"))
    tmp.mkdir(parents=True, exist_ok=True)
    inp = tmp / f"{title}.bind"
    inp.write_text(molecular_input(symbols, xyz, charge, title, extra_print))
    for suffix in (".HAM", ".OV"):                # bind ajoute aux fichiers existants : repartir de zéro
        (tmp / f"{title}.bind{suffix}").unlink(missing_ok=True)
    r = subprocess.run([str(find_bind()), inp.name], cwd=tmp, capture_output=True, text=True)
    out = tmp / f"{title}.bind.out"
    if r.returncode != 0 or not out.exists():
        raise RuntimeError(f"bind a échoué ({r.returncode}) : {r.stderr[-500:]}")
    d = parse_output(out)
    # coordonnées exactement passées à bind (10 décimales) ; la sortie de bind ne les imprime qu'à 6 décimales
    run = BindRun(symbols=d["symbols"], xyz=np.round(np.asarray(xyz, dtype=float), 10), n_electrons=d["n_electrons"], charge=charge, valence=d["valence"],
                  orb_atom=d["orb_atom"], orb_label=d["orb_label"],
                  H=read_dump(tmp / f"{title}.bind.HAM"), S=read_dump(tmp / f"{title}.bind.OV"),
                  energies_bind=d.get("energies_dos", d["energies"]), total_energy_bind=d["total_energy"],
                  mulliken_bind=d["mulliken"], workdir=tmp,
                  files={"input": inp, "output": out})
    if not keep and not workdir:
        shutil.rmtree(tmp, ignore_errors=True)
        run.workdir = None
    return run


if __name__ == "__main__":                        # étape 0 : H, S et ε de H₂O (ou d'un autre xyz)
    import sys
    import scipy.linalg as sl
    np.set_printoptions(precision=4, suppress=True, linewidth=140)
    f = sys.argv[1] if len(sys.argv) > 1 else str(PKG.parent.parent / "tests" / "data" / "h2o.xyz")
    run = run_molecule(f)
    H, S = run.H[0], run.S[0]
    print("orbitales :", [f"{run.symbols[a]}{a + 1} {l}" for a, l in zip(run.orb_atom, run.orb_label)])
    print("H (eV) =\n", H, "\nS =\n", S)
    e = sl.eigh(H, S, eigvals_only=True)
    print("ε eigh(H, S) :", e)
    print("ε bind       :", run.energies_bind)
    print("écart max    :", np.abs(np.sort(e) - np.sort(run.energies_bind)).max(), "eV")

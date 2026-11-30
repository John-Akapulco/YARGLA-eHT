#!/usr/bin/env python3
"""Diagramme de Walsh : calcul eHT (bind) d'une suite de géométries d'une molécule.

Entrée (JSON sur stdin) :
  {"geoms": [[["O", x, y, z], ["H", x, y, z], ...], ...],   # une liste d'atomes (Å) par point du balayage
   "charge": 0, "hij": "weighted"}                         # ou "nonweighted" (Hoffmann 1963)
Sortie (JSON sur stdout) :
  {"orbitals": [{"atom": 1, "name": "s"}, ...],            # orbitales atomiques (mêmes pour tous les points)
   "electrons": 8,
   "points": [{"E": [...], "C": [[...], ...], "pg": "C2v"}, ...]}   # énergies (eV), coefficients réels, groupe ponctuel
ou {"error": "...", "error_en": "..."}.

Chaque point : poscar2bind.py (même interpréteur, importé une fois) -> bind -> yargla-eht avec un gabarit réduit au
marqueur de données, d'où l'on relit les niveaux et les coefficients. Groupe ponctuel complet (notation de
Schoenflies) par pymatgen (PointGroupAnalyzer, sans spglib), s'il est installé.
Variables : EHT_BIND (bind), EHT_VIEW (yargla-eht). Licence BSD 2-clauses.
"""
import concurrent.futures as cf
import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
MAX_POINTS, MAX_ATOMS = 61, 40


def find_bind():
    for c in (os.environ.get("EHT_BIND"), shutil.which("bind"),
              str(Path.home() / "codes/yaehmop/tightbind/build/bind")):
        if c and os.access(c, os.X_OK):
            return c
    raise RuntimeError("bind introuvable (export EHT_BIND=/chemin/vers/bind)")


def point_group(geom):
    try:
        from pymatgen.core import Molecule
        from pymatgen.symmetry.analyzer import PointGroupAnalyzer
        sym = PointGroupAnalyzer(Molecule([a[0] for a in geom], [a[1:4] for a in geom]), tolerance=0.05).sch_symbol
        return {"D*h": "D∞h", "C*v": "C∞v"}.get(sym, sym)
    except Exception:
        return ""


def main():
    req = json.load(sys.stdin)
    geoms, charge = req["geoms"], float(req.get("charge", 0))
    weighted = req.get("hij", "weighted") != "nonweighted"
    if not (1 <= len(geoms) <= MAX_POINTS) or any(not (1 <= len(g) <= MAX_ATOMS) for g in geoms):
        raise ValueError(f"de 1 à {MAX_POINTS} géométries de 1 à {MAX_ATOMS} atomes")
    bind, view = find_bind(), os.environ.get("EHT_VIEW", str(HERE.parent / "bin" / "yargla-eht"))
    import poscar2bind
    tmp = Path(tempfile.mkdtemp(prefix="walsh_"))
    try:
        (tmp / "t.html").write_text("/*__EHTVIEW_DATA__*/\n")
        for n, g in enumerate(geoms):
            xyz = tmp / f"p{n:02d}.xyz"
            xyz.write_text(f"{len(g)}\nWalsh {n}\n" + "".join(f"{a[0]} {a[1]:.6f} {a[2]:.6f} {a[3]:.6f}\n" for a in g))
            with contextlib.redirect_stdout(io.StringIO()):
                poscar2bind.main([str(xyz), "-o", str(tmp / f"p{n:02d}.bind"), "--charge", str(charge),
                                  "--no-coop", "--pdos", "none"])
            if not weighted:                        # formule de Hoffmann (1963) : H_ij = K S_ij (H_ii + H_jj) / 2
                b = tmp / f"p{n:02d}.bind"
                b.write_text(b.read_text().replace("\nPrint\n", "\nNonweighted Hij\n\nPrint\n", 1))

        def run(n):
            b = f"p{n:02d}.bind"
            r = subprocess.run([bind, b], cwd=tmp, capture_output=True, text=True, timeout=120)
            if r.returncode or not (tmp / (b + ".out")).exists():
                raise RuntimeError(f"bind a échoué au point {n + 1} : {(r.stdout + r.stderr)[-300:]}")
            r = subprocess.run([view, b, "-bind", bind, "-template", "t.html", "-o", f"p{n:02d}.js", "-nofrag"],
                               cwd=tmp, capture_output=True, text=True, timeout=120)
            s = (tmp / f"p{n:02d}.js").read_text() if r.returncode == 0 else ""
            if not s:
                raise RuntimeError(f"yargla-eht a échoué au point {n + 1} : {(r.stdout + r.stderr)[-300:]}")
            d = json.loads(s[s.index("{"):s.rindex("}") + 1])
            ko = d["korb"][0]
            return d, {"E": ko["E"], "C": ko["re"], "pg": point_group(geoms[n])}

        with cf.ThreadPoolExecutor(max_workers=min(8, os.cpu_count() or 2)) as ex:
            res = list(ex.map(run, range(len(geoms))))
        d0 = res[0][0]
        out = {"orbitals": [{"atom": o["atom"], "name": o["name"]} for o in d0["orbitals"]],
               "electrons": d0["electrons"], "points": [p for _, p in res]}
        json.dump(out, sys.stdout, separators=(",", ":"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:                                  # message lisible pour la page
        json.dump({"error": f"calcul impossible : {e}", "error_en": f"calculation failed: {e}"}, sys.stdout)

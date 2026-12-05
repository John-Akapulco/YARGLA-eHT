"""yaehmop-react input.yaml --out results.json --table [--csv atoms.csv]

Entrée YAML (ou directement un fichier .xyz) :
    geometry: pyridine.xyz      # chemin relatif au fichier YAML ; ou liste « - [N, x, y, z] »
    charge: 0
    spin: null                  # 2S ; null = règle de Hund
    mode: lowdin                # lowdin | mulliken (indices de Fukui)
    pi: true                    # orbitales frontières π (molécules planes)
    eta: half                   # half : η = (IP − EA)/2 ; full : η = IP − EA
    ref_homo: null              # ε_HO de référence (eV) pour la nucléophilie de Domingo
    eps_R: null                 # référence des superdélocalisabilités (défaut : milieu du gap)
    polarizability: lowdin      # lowdin | hii | full_response | null
    localization: false         # true, ou liste d'atomes (à partir de 1) : L⁺, L⁻, L• (expérimental)
    deg_tol: 1.0e-3             # tolérance de dégénérescence (eV)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .api import run_react

KEYS = ("charge", "spin", "mode", "pi", "eta", "ref_homo", "eps_R", "polarizability", "localization", "deg_tol")


def load_input(path):
    p = Path(path)
    if p.suffix.lower() == ".xyz":
        return {"structure": p, "title": p.stem}
    import yaml
    cfg = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    geo = cfg.get("geometry")
    if geo is None:
        raise SystemExit("entrée : clé « geometry » manquante")
    if isinstance(geo, str):
        structure = (p.parent / geo).resolve()
    else:
        structure = ([str(a[0]) for a in geo], [[float(v) for v in a[1:4]] for a in geo])
    unknown = set(cfg) - set(KEYS) - {"geometry", "title"}
    if unknown:
        raise SystemExit(f"entrée : clés inconnues {sorted(unknown)}")
    kw = {k: cfg[k] for k in KEYS if k in cfg}
    if "deg_tol" in kw:
        kw["deg_tol"] = float(kw["deg_tol"])
    return {"structure": structure, "title": cfg.get("title", p.stem), **kw}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="yaehmop-react", description="Descripteurs de réactivité EHT (YAeHMOP)")
    ap.add_argument("input", help="fichier YAML ou xyz")
    ap.add_argument("--out", help="résultats JSON")
    ap.add_argument("--csv", help="tableau par atome en CSV")
    ap.add_argument("--table", action="store_true", help="affiche les tableaux")
    for k in ("charge", "spin"):
        ap.add_argument(f"--{k}", type=int)
    ap.add_argument("--mode", choices=["lowdin", "mulliken"])
    ap.add_argument("--pi", action="store_true", default=None)
    ap.add_argument("--eta", choices=["half", "full"])
    a = ap.parse_args(argv)
    kw = load_input(a.input)
    for k in ("charge", "spin", "mode", "pi", "eta"):
        if getattr(a, k) is not None:
            kw[k] = getattr(a, k)
    res = run_react(**kw)
    if a.out:
        res.to_json(a.out)
    if a.csv:
        res.to_csv(a.csv)
    if a.table or not (a.out or a.csv):
        print(f"== {res.title} ==")
        print(res.table())
    bad = [k for k, v in res.checks.items() if v.get("ok") is False]
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

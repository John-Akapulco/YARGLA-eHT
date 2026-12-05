# yaehmop_react : descripteurs de réactivité au-dessus de YAeHMOP (Hückel étendu)

`yaehmop_react` relit le hamiltonien H et le recouvrement S calculés par `bind` (YAeHMOP), sans modifier son code C.
Il en tire :

- **les charges et les ordres de liaison** : Mulliken, Löwdin, Wiberg (base de Löwdin), Mayer ;
- **la réactivité globale** (DFT conceptuelle, Koopmans) : IP, EA, χ, μ, η, S, ω, ω±, ΔN_max, transfert de charge,
  nucléophilie de Domingo ;
- **la réactivité locale** : fonctions de Fukui condensées f⁻, f⁺, f⁰ et descripteur dual Δf (Löwdin ou Mulliken),
  s±, ω±, avec une option π pour les molécules planes ;
- **les grandeurs de réponse** : polarisabilités atome-atome (trois modes), superdélocalisabilités S_E, S_N, S_R, et
  énergies de localisation L⁺, L⁻, L• (expérimentales) ;
- **pour les solides** : charges avec les poids des points k, bords de bandes, f± par fenêtres de PDOS, mollesse
  locale au niveau de Fermi pour les métaux.

Les formules, conventions et choix de signe sont dans [docs/formulas.md](docs/formulas.md). Les constats sur bind
(format des fichiers binaires, précision) sont dans [NOTES.md](NOTES.md).

## Installation

Il faut `bind`, compilé comme indiqué dans le README principal de YARGLA-eHT. `yaehmop_react` le cherche dans
`$EHT_BIND`, puis dans `~/codes/yaehmop/tightbind/build/bind`, puis dans le PATH. Les paramètres sont lus dans
`$YAEHMOP_PARMS`, ou à côté des sources de bind.

```
cd yaehmop_react
pip install -e ".[yaml,rdkit,test]"    # numpy, scipy ; pyyaml (YAML), rdkit (SMILES, contrôle croisé), pytest
```

Pour les solides, `scripts/poscar2bind.py` (dans le dépôt) a besoin d'ASE. Sans installation, on peut aussi lancer
`PYTHONPATH=src python -m yaehmop_react.cli …`.

## Utilisation

### Ligne de commande

```
yaehmop-react examples/pyridine.yaml --table --out pyridine.json --csv pyridine.csv
yaehmop-react molecule.xyz --charge 1 --pi --eta full
```

Entrée YAML (toutes les clés sauf `geometry` sont facultatives) :

```yaml
title: pyridine
geometry: ../tests/data/pyridine.xyz   # chemin relatif au YAML, ou liste « - [N, x, y, z] » en Å
charge: 0
spin: null                # 2S ; null = règle de Hund
mode: lowdin              # lowdin | mulliken (fonctions de Fukui)
pi: true                  # orbitales frontières π (molécules planes)
eta: half                 # half : η = (IP − EA)/2 ; full : η = IP − EA
ref_homo: null            # ε_HO de référence (eV) pour la nucléophilie de Domingo
eps_R: null               # référence des superdélocalisabilités (défaut : milieu du gap)
polarizability: lowdin    # lowdin | hii | full_response | null
localization: [2, 3, 4]   # true (tous les atomes lourds) ou liste d'atomes : L⁺, L⁻, L• (expérimental)
deg_tol: 1.0e-3           # tolérance de dégénérescence (eV)
```

Les sorties comprennent :

- un tableau par atome : Q (Mulliken et Löwdin), f⁻, f⁺, f⁰, Δf, s±, ω±, S_E, S_N, S_R, auto-polarisabilité et, sur
  demande, L± ;
- un tableau par liaison : d en Å, Wiberg, Mayer ;
- le bloc global de DFT conceptuelle ;
- les énergies et occupations des OM, la matrice des polarisabilités et les contrôles internes.

Le code de sortie vaut 1 si un contrôle échoue.

### Exemple complet : pyridine (`examples/pyridine.yaml`)

`examples/pyridine.json` et `examples/pyridine.csv` sont les sorties de la commande ci-dessus. Extrait du tableau :

```
atome    Q_mulliken    Q_lowdin     f_minus      f_plus        dual
N1          -0.8111     -0.6704      0.0000      0.2431      0.2431
C2           0.3553      0.3114      0.2454      0.1807     -0.0647
C3          -0.0613     -0.0376      0.2546      0.0338     -0.2208
C4           0.1032      0.1288      0.0000      0.3278      0.3278
```

Ce qu'on y lit (orbitales frontières π) :

- f⁺ est élevé en C2 et C4 : c'est là que se fait l'attaque nucléophile (Chichibabin en 2).
- L⁺ est plus faible en C3 (3,54 eV) qu'en C2 (3,71 eV) et C4 (4,36 eV) : la substitution électrophile, difficile,
  se fait en 3.
- L'azote porte une charge négative.
- Sans `pi: true`, la HO est le doublet n de l'azote, et f⁻(N) = 0,51.

### Entrée SMILES et contrôle par RDKit

Avec RDKit (`pip install rdkit`), une molécule peut être donnée par son SMILES :

```
yaehmop-react --smiles "c1ccncc1" --pi --table --save-xyz pyridine.xyz
yaehmop-react --smiles "C[NH3+]" --rdkit-check        # charge = charge formelle du SMILES
```

La géométrie vient d'ETKDG puis de MMFF94 (UFF si MMFF n'a pas de paramètres). Les atomes lourds sont dans l'ordre
du SMILES, puis viennent les H. Le programme affiche un avertissement : MMFF peut donner une géométrie peu réaliste
pour un système conjugué (doubles liaisons localisées de l'azulène, CO₂ coudé). `--save-xyz` écrit la géométrie
pour la vérifier ou la corriger. Dans un YAML, la clé `smiles:` remplace `geometry:`.

`--rdkit-check` (clé YAML `rdkit_check: true`) compare H, S, les énergies et les charges de bind à celles de
`rdkit.Chem.rdEHTTools`, qui embarque le même YAeHMOP. Les matrices sont identiques et les énergies coïncident à
1e-13 eV ; le contrôle `rdkit_vs_bind` signale tout écart.

### API Python

```python
from yaehmop_react.api import run_react
r = run_react("tests/data/azulene.xyz", pi=True, localization=True)
r = run_react(smiles="c1ccc2cccccc12", pi=True, cross_check_rdkit=True)   # avec RDKit
print(r.table())
r.to_json("azulene.json"); r.to_csv("azulene.csv")
r.atoms["dual"], r.global_["omega"], r.bonds[0]["wiberg"]
```

On peut aussi enchaîner les modules soi-même : `io.run_molecule` → `core.from_run` → `population.populations`,
`global_cdft.from_solution`, `local.from_run`, `response.polarizabilities`… Pour un solide :
`solid.reactivity(solid.run_crystal("NaCl.POSCAR", kmesh=(6, 6, 6)))`.

### Cas de référence

`python docs/reference_cases.py` recalcule les valeurs citées dans ce README et dans `docs/formulas.md` et les
compare aux valeurs attendues : acènes, azulène, pyridine, acroléine, aniline, NaCl, diamant, Na, Al.
`python docs/charges.py` réécrit `docs/charges.md` (comparaison Mulliken/Löwdin).

## Tests

```
cd yaehmop_react && python -m pytest -q       # 100 tests ; ceux qui lancent bind sont sautés s'il est absent
```

## Limites

- L'EHT n'a pas de répulsion électronique : l'énergie totale et les ΔE (énergies de localisation comprises) sont
  qualitatives, et seul l'ordre des sites compte.
- Les charges dépendent des VSIP et des exposants de Slater de `eht_parms.dat`. Löwdin est moins sensible que
  Mulliken à l'étendue de la base, mais reste une convention ; les deux sont fournies.
- Les fonctions de Fukui sont en approximation d'orbitales frontières, avec des orbitales gelées. C'est exact en EHT
  non autocohérente, mais sans relaxation : il n'y a pas d'option SCC.
- En couche ouverte, f⁺ = f⁻ (SOMO), et il n'y a ni séparation de spin ni polarisation de spin (pas de couplage
  hyperfin de contact).
- S_E et S_N dépendent de ε_R. Les énergies L dépendent de la géométrie figée et de l'orbitale retirée.
- Les géométries de `tests/data` viennent de RDKit (ETKDG) et MMFF94. MMFF localise les doubles liaisons de
  l'azulène : la géométrie est symétrisée en C₂v. Celle de CO₂ est écrite à la main (linéaire, C=O 1,16 Å).
- Les tendances diffèrent parfois du Hückel simple. Pour l'acroléine, f⁺(C2) > f⁺(C4) en EHT (docs/formulas.md §4).
- Solides : le maillage de points k doit être assez fin pour un métal (σ = 0,1 eV par défaut). Pour NaCl, les
  paramètres standard donnent un gap EHT irréaliste (26 eV).

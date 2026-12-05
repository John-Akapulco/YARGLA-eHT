# Notes de reconnaissance (étape 0) : YAeHMOP / bind vu depuis Python

Constats faits le 05/12/2026 sur `bind` compilé depuis github.com/greglandrum/yaehmop (commit 4ded45b),
`~/codes/yaehmop/tightbind/build/bind`, paramètres `~/codes/yaehmop/tightbind/eht_parms.dat`.

## Installation et appel

- `bind` n'est pas dans le PATH : chemin donné par `$EHT_BIND` (défaut `~/codes/yaehmop/tightbind/build/bind`).
  `eht_parms.dat` : `$YAEHMOP_PARMS` (défaut à côté des sources).
- `rdkit.Chem.rdEHTTools` (RDKit 2025.09, installé dans `mp-api` le 05/12/2026) contient une copie de YAeHMOP :
  sur les molécules de `tests/data`, ses H et S sont **identiques bit à bit** à ceux de bind (mêmes paramètres,
  même Wolfsberg–Helmholz pondéré), rangés de la même façon (triangle supérieur). Ses énergies orbitalaires sont en
  double précision et coïncident avec `eigh(H, S)` à 1e-13 eV : le critère « 1e-6 eV » de l'étape 1 est vérifié
  strictement par ce biais (`tests/test_rdkit.py`). Ses charges de Mulliken diffèrent de celles de bind de < 1e-7.
  Il ne donne pas la table orbitale → atome ni le mode cristal : bind reste le moteur ; rdEHTTools sert de contrôle
  croisé (`yaehmop-react --rdkit-check`, `rdkit_tools.cross_check`).
- Python : environnement conda `mp-api` (numpy, scipy 1.17, pyyaml, pytest).

## Commande reproductible (critère de l'étape 0)

```
cd yaehmop_react
PYTHONPATH=src python -m yaehmop_react.io tests/data/h2o.xyz
```

écrit une entrée `Molecular`, lance `bind`, relit H, S et les ε, et compare les ε de `eigh(H, S)` à ceux de bind.

## Ce que bind expose (molécule)

| Donnée | Comment l'obtenir | Précision |
|---|---|---|
| H, S | mots-clés `Dump Hamil`, `Dump Overlap` → `<entrée>.HAM`, `<entrée>.OV` (binaire) | double |
| H, S (texte) | `Print` : `hamil`, `overlap` (triangle supérieur seulement) | 4 décimales |
| ε, occupations | `Print` : `orbital energies` → section « Energies (in eV) and Occupation Numbers » | 6 chiffres significatifs (%lg) |
| ε (mieux) | `Average Properties` → courbe « TOTAL DENSITY OF STATES » | 6 décimales, mais stockées en **float** (`bind.h:621`) |
| énergie totale | ligne `Total_Energy:` | 3 décimales |
| charges de Mulliken | `Print` : `net charges` | 6 décimales |
| matrice de charge | `Print` : `charge matrix` | 4 décimales |
| fonctions d'onde | `Print` : `wave functions` (OM en lignes) | 4 décimales |
| électrons de valence | « ATOM: O … # Valence Electrons: 6 » (sortie) ou colonne Nvalen de `eht_parms.dat` | entier |
| table orbitale → atome | `Print` : `orbital mapping` → « ; Orbital Mapping » | — |
| niveau de Fermi | `Print` : `fermi` (solides) | — |

## Format des fichiers binaires .HAM / .OV

`kpoints.c` (lignes 251–307) et `genutil.c:dump_hermetian_mat` : `int32 nk`, `int32 n`, puis `nk` matrices n×n de
`float64` en ordre C. bind stocke une matrice hermitienne avec la **partie réelle dans le triangle supérieur**
(diagonale comprise) et la partie imaginaire dans le triangle inférieur strict ; pour une molécule le triangle
inférieur vaut 0. On symétrise à partir du triangle supérieur. bind **ajoute** au fichier existant (`O_APPEND`) : le
supprimer avant chaque calcul. Convention de signe de la partie imaginaire pour les points k : à vérifier à l'étape 7
(la routine `cboris` attend, en Fortran, le réel dans le triangle inférieur et l'imaginaire dans le supérieur, ce qui
correspond en mémoire C au réel en haut).

## Ordre des orbitales atomiques

Par atome, dans l'ordre de la géométrie : s, px, py, pz, puis dx²−y², dz², dxy, dxz, dyz, puis les f
(`genutil.c`, lignes 300–370). Les étiquettes de la table : `2s`, `2px`, `3dx2y2`, `3z2`…

## Hamiltonien

H_ii = VSIP de `eht_parms.dat` ; H_ij = K' S_ij (H_ii + H_jj)/2 avec la **formule pondérée** par défaut
(`details->weighted_Hij = 1`, driver.c:53 ; mot-clé `Nonweighted Hij` pour l'enlever) :
K' = K + Δ² + Δ⁴(1 − K), Δ = (H_ii − H_jj)/(H_ii + H_jj), K = 1,75. Vérifié sur H₂O : H(O 2s, H 1s) = −20,0502 eV
= 1,895 × 0,4610 × (−32,3 − 13,6)/2.

## Contrôle eigh(H, S) contre bind

- H₂ (deux orbitales) : ε = (H₁₁ ± H₁₂)/(1 ± S) analytique = bind à tous les chiffres imprimés.
- Avec les énergies de la courbe DOS : |Δε| ≤ 3·10⁻⁶ eV sur H₂O, CO₂, naphtalène, azulène, aniline, pentacène.
  Cette limite vient de bind (énergies stockées en simple précision : demi-ulp ≈ |ε| × 2⁻²⁴, 2·10⁻⁶ eV à 32 eV),
  pas du calcul : le critère « 1e-6 eV » du plan ne peut être vérifié qu'à cette précision près.
- bind regroupe dans la DOS les niveaux distants de moins de `DOS_DEGEN_TOL` = 1 meV (bind.h:182) et n'écrit que
  l'énergie du plus bas du groupe : la comparaison se fait groupe par groupe (benzène et NH₃ de géométrie MMFF :
  paires quasi dégénérées séparées de ~10⁻⁴ eV).
- **Aucune divergence** entre H, S de bind et `eigh(H, S)` à la précision des sorties de bind ; en double précision
  (énergies de rdEHTTools, mêmes H et S) l'écart est de 1e-13 eV.
- La sortie de bind n'imprime les coordonnées qu'à 6 décimales : `BindRun.xyz` garde celles de l'entrée (10).

## Pièges

- La géométrie RDKit/MMFF de CO₂ est fausse (coudée, C–O 1,40 Å) : `tests/data/co2.xyz` est écrit à la main.
- Pour une molécule sans « Average Properties », bind n'écrit pas la DOS : on l'ajoute toujours.

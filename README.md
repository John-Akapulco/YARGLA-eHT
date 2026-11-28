# ehtview : visualiser bandes, DOS, COOP/COHP et orbitales cristallines (Hückel étendu)

[![Licence : BSD-2-Clause](https://img.shields.io/badge/licence-BSD--2--Clause-blue.svg)](LICENSE)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96.svg?logo=fortran&logoColor=white)](src/)

`ehtview` est un petit programme **Fortran 2018** qui lit les sorties du programme `bind` de
[YAeHMOP](https://github.com/greglandrum/yaehmop) (Hückel étendu pour solides). Il produit **une page HTML
autonome**, qui s'ouvre par double-clic, sans serveur, sans bibliothèque et sans connexion :

- structure de bandes, avec **fat bands** (poids de Mulliken par élément et par orbitale s/p/d) ;
- DOS totale et projetées ;
- COOP et populations de Hamilton (−HP, l'analogue eHT du −COHP), par liaison ;
- en option, le **−COHP**, le **COOP** et le **COBI de LOBSTER** (`COHPCAR.lobster`, `COOPCAR.lobster`,
  `COBICAR.lobster`) à côté de l'eHT, pour comparaison ; l'intégrale du COBI à E_F, l'ICOBI, est un indice de liaison ;
- **l'orbitale cristalline d'une bande à plusieurs points k** : les points de haute symétrie du chemin (k = 0,
  π/a…) et les milieux des segments (π/2a…). Elle est dessinée à la manière de R. Hoffmann (*Solids and
  Surfaces*), avec des lobes dont la taille suit le coefficient et le remplissage suit la phase, et elle est
  accompagnée du tableau des coefficients ;
- la **zone de Brillouin** (3D, orientable à la souris) avec les points spéciaux et le chemin des bandes.

La page et l'interface `eht-gui` existent en **français et en anglais américain** : petits drapeaux en haut à
droite. Le choix est mémorisé par le navigateur ; à la première visite, la langue suit celle du navigateur.

Le programme est destiné aux étudiants de Master : environ 1 700 lignes de Fortran commentées en français, un
module par tâche, un Makefile d'une trentaine de lignes, et une page HTML en JavaScript pur.

## Contenu du dépôt

| Dossier | Contenu |
|---|---|
| `src/`, `share/`, `Makefile` | le programme `ehtview` (Fortran) et le modèle de page HTML |
| `scripts/eht-run` | une commande : structure → entrée → bind → page HTML |
| `scripts/eht-gui` | interface locale dans le navigateur : préparer, lancer et retrouver les calculs |
| `scripts/poscar2bind.py` | POSCAR / CIF → entrée bind (k-points, chemin de bandes, PDOS, COOP/HP) |
| `scripts/bind2csv.py` | sorties bind → fichiers CSV et figure matplotlib (sans navigateur) |
| `examples/` | six TP (chaîne H, fluor cubique, diamant, Na, Si, graphite) avec fiches et résultats attendus |

## Installation

Trois briques : `bind` (le calcul, en C), `ehtview` (Fortran) et les scripts Python.

### 1. Compiler `bind` (YAeHMOP)

Il faut un compilateur C et CMake (≥ 3.10). Ce qui suit a été fait sous macOS 12, avec Apple clang 14 et CMake 4.4,
sur le commit `4ded45bb` de YAeHMOP. Aucune modification du source ni aucun flag spécial n'ont été nécessaires.

```bash
git clone https://github.com/greglandrum/yaehmop ~/codes/yaehmop
cd ~/codes/yaehmop/tightbind
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release   # diagonaliseur interne, sans BLAS/LAPACK
make -j4                              # -> build/bind
./bind --help 2>&1 | head -3          # contrôle rapide
```

- Le chemin de `eht_parms.dat` (paramètres de Hückel étendu) est **inscrit dans `bind` à la compilation**. Si on
  déplace le clone, il faut recompiler.
- `-DUSE_BLAS_LAPACK=ON` accélère les grosses mailles (option **non testée** ici).
- Sous Linux : `sudo apt install build-essential cmake`, puis les mêmes commandes.
- Facultatif : les utilitaires historiques `fit_dos`, `fit_coop`… (dans `tightbind/utils`) ne sont pas nécessaires ;
  ils sont interactifs et `ehtview` / `bind2csv.py` les remplacent.

### 2. Compiler `ehtview`

Il faut `gfortran` (version 9 ou plus).

```bash
# gfortran par conda (c'est ce qui a été fait ici : environnement « eht », gfortran 16.2)
conda create -n eht -c conda-forge gfortran make
cd ehtview
conda run -n eht make          # -> bin/ehtview ; le modèle HTML est share/ehtview_template.html
```

Le chemin du modèle HTML est inscrit dans l'exécutable à la compilation. Si on déplace le dossier, il faut
recompiler, ou définir `EHTVIEW_TEMPLATE=/chemin/ehtview_template.html`.

### 3. Scripts Python

```bash
pip install -r scripts/requirements.txt      # ASE, numpy, matplotlib, spglib 2.6
export YAEHMOP_PARMS=~/codes/yaehmop/tightbind/eht_parms.dat   # valeur par défaut de poscar2bind.py
```

`poscar2bind.py` lit `eht_parms.dat` pour compter les électrons de valence et les orbitales. Il doit donc lire le
même fichier que `bind`.

## Utilisation

Trois façons de faire, de la plus guidée à la plus détaillée.

### Interface dans le navigateur : `eht-gui`

```bash
export EHT_PYTHON=$(which python)     # un Python avec ASE (inutile si python3 l'a déjà)
python3 scripts/eht-gui                # ouvre http://127.0.0.1:8765 ; Ctrl-C pour arrêter
python3 scripts/eht-gui --scan ~/mes_tests   # liste aussi les calculs de ce dossier
```

On charge un POSCAR ou un CIF (ou l'exemple du diamant), éventuellement un fichier de paramètres eHT ajustés
(`--params`), on règle les points k, le chemin de bandes, les DOS
projetées (par élément, par couche s/p/d ou par orbitale p_x, p_y, p_z…), les fat bands par orbitale et les liaisons. L'**aperçu** se met à jour à chaque changement, sans lancer bind : formule, nombre
d'électrons et d'orbitales, grille de k et nombre de points obtenus, chemin de bandes, liaisons retenues pour le
COOP, entrée bind complète et **commande `eht-run` équivalente**. Une **vue 3D de la structure cristalline** montre la maille
réellement envoyée à bind (après `--primitive` le cas échéant) : rotation à la souris, vues selon a, b, c,
supermailles, étiquettes (élément ou numéro d'atome de l'entrée bind), export PNG. Les liaisons y suivent le
critère du COOP, et un clic sur une liaison du tableau de l'aperçu la surligne dans la structure. **Mesures** : un clic sur 2, 3 ou 4 atomes
donne la distance, l'angle de valence (au sommet du 2ᵉ atome) ou l'angle dièdre (convention IUPAC, −180° à
+180°). Les atomes hors de la maille d'origine sont repérés par leur translation, par exemple `C2(+1,0,0)`.
Les mesures s'accumulent dans un historique copiable en CSV. La carte **Calculs**, en tête de page, liste tous les
calculs trouvés (une entrée `NOM.bind` avec sa sortie `NOM.bind.out`) dans `eht_calculs`, dans les exemples du
dépôt et dans les dossiers ajoutés par `--scan DOSSIER` (option répétable). On les **classe** par périodicité du
calcul (0D molécule, 1D chaîne, 2D couche, 3D cristal), par dimensionnalité du réseau de liaisons (le graphite est
2D, un cristal moléculaire 0D ; méthode des graphes périodiques de Larsen *et al.*, *Phys. Rev. Mater.* 2019, 3,
034003), par caractère électronique (gap le long du chemin des bandes), par système chimique, par paramètres
(standard ou ajustés), par dossier ou par date, et on les filtre par nom, formule ou élément. La **zone de Brillouin** de la maille s'affiche
aussi, avec les points spéciaux et le chemin des bandes choisi (automatique ou saisi). « Calculer » lance le calcul en arrière-plan,
affiche le journal, puis donne le lien vers la page ehtview. Les calculs sont rangés dans `./eht_calculs/NOM/`
(option `--workdir`) et restent accessibles dans la liste « Calculs déjà faits ».

Le serveur n'utilise que la bibliothèque standard de Python et n'écoute que sur `127.0.0.1` : il n'est pas
joignable depuis un autre ordinateur. Options : `--port 8765`, `--workdir DOSSIER`, `--no-browser`.

### Une commande : `eht-run`

```bash
scripts/eht-run POSCAR                                   # -> ./NOM_eht/NOM_view.html, ouverte à la fin
scripts/eht-run -n diamant diamond.POSCAR --cohp --kspacing 0.2
scripts/eht-run -v "-sigma 0.3 -nomid" --csv KC8.cif --primitive --cohp
```

Les options d'eht-run se placent **avant** la structure (`-n NOM`, `-d DOSSIER`, `-v "options d'ehtview"`,
`--csv`, `--no-open`) ; tout ce qui suit la structure va à `poscar2bind.py`. Si l'entrée bind n'a pas changé,
bind n'est pas relancé. Programmes utilisés : `EHT_PYTHON` (défaut `python3`, doit avoir ASE), `EHT_BIND`
(défaut : `bind` du PATH, sinon `~/codes/yaehmop/tightbind/build/bind`), `EHT_VIEW` (défaut `bin/ehtview`).

### Étape par étape

```bash
export EHT_BIND=~/codes/yaehmop/tightbind/build/bind     # sinon ehtview cherche « bind » dans le PATH

python scripts/poscar2bind.py POSCAR --cohp -o phase.bind   # entrée bind (+ phase.bind.meta.json)
$EHT_BIND phase.bind                  # le calcul principal (DOS, COOP, bandes)
bin/ehtview phase.bind                # -> phase_view.html
open phase_view.html                  # macOS ; xdg-open sous Linux

python scripts/bind2csv.py phase.bind --fermi-zero   # facultatif : CSV + phase.png/.pdf
```

Exemple complet sur le diamant : `cd examples/03_diamant && python ../../scripts/poscar2bind.py diamant.POSCAR --cohp -o
diamant.bind`, puis les mêmes commandes.

Options principales de `poscar2bind.py` (`--help` pour la liste complète) :

| Option | Rôle (défaut) |
|---|---|
| `--kspacing 0.30` / `--kmesh N1 N2 N3` | grille de k (KSPACING façon VASP, 2π inclus), réduite par renversement du temps seulement |
| `--primitive` | maille primitive standard (spglib ; la version 2.7 est refusée) |
| `--charge Q` | charge de la maille |
| `--path 'GXMG,RX'` / `--no-band` / `--band-npts 30` | chemin de bandes (défaut : chemin automatique d'ASE) |
| `--pdos element-l\|orbital\|element\|atom\|none` | projections de DOS (`orbital` : s, p_x, p_y, p_z… séparés) |
| `--params FICHIER` | paramètres eHT propres à certains éléments, au format `eht_parms.dat` (écrits dans l'entrée bind, section `Parameters`) |
| `--bond-scale 1.20` / `--rcut R` | liaisons retenues pour le COOP : d < 1,2 × (r_cov A + r_cov B), ou d < R |
| `--cohp` | ajoute les populations de Hamilton (−HP ≈ −COHP) |
| `--rcut-overlap 12` | portée (Å) des recouvrements ; garder ≥ 12 Å pour K, Cs… |

Pièges de l'entrée bind à connaître si on l'écrit à la main : les extrémités des vecteurs de réseau (`&`) doivent
être les atomes de plus grand numéro ; dans les PDOS, la continuation `\` doit finir la ligne sans virgule avant ;
les lignes sont limitées à 2048 caractères.

`ehtview` lance lui-même deux petits calculs bind supplémentaires et les garde pour les fois suivantes :

| Fichier créé | Contenu | Relancé si… |
|---|---|---|
| `phase.korb.bind(.out)` | coefficients et matrice de charge aux points k de la galerie | l'entrée a changé |
| `phase.fat.bind(.out)` | matrice de charge le long du chemin de bandes (fat bands) | l'entrée a changé |

Options :

```
-sigma S          largeur des gaussiennes de lissage (eV)          [0.15]
-de D             pas de la grille en énergie (eV)                  [0.02]
-k LAB k1 k2 k3   ajoute un point k pour les orbitales (coordonnées réduites), ex. -k M 0.5 0.5 0
-nospecial        ne prend pas les points spéciaux du chemin
-nomid            n'ajoute pas les milieux des segments (k = π/2a…)
-noorb, -nofat    pas d'orbitales / pas de fat bands
-fatorb           fat bands par orbitale (C-px, C-py, C-pz…) au lieu de par couche (C-s, C-p)
-lobster F        ajoute COHPCAR.lobster ;  -lobcoop F : COOPCAR.lobster ;  -lobcobi F : COBICAR.lobster
-bind EXE  -template F  -o page.html
```

L'entrée bind doit contenir `orbital mapping` dans le bloc `Print` et la section `Average Properties` avec des
`K Points` explicites. Les fichiers écrits par `scripts/poscar2bind.py` respectent déjà ces conditions.

## Exemples pédagogiques

Le dossier [`examples/`](examples/README.md) contient six TP, du plus simple au plus riche, repris de
l'article d'Avery, Ludowieg, Autschbach et Zurek (*J. Chem. Educ.* 2018, 95, 331) : chaîne d'hydrogène, fluor
cubique hypothétique, diamant, sodium, silicium et graphite. Chaque fiche (`TP.md`) donne la commande, les
questions et, pour l'enseignant, les résultats attendus comparés à ceux de l'article.

Premier contact : la chaîne d'hydrogène, avec une page déjà calculée à ouvrir directement.

```bash
open examples/01_chaine_H/H_chaine_2A_view.html
```

On y retrouve la figure de Hoffmann : en **k = 0 (Γ)** toutes les 1s sont en phase (liant, bas de bande) ; en
**k = π/a (X)** les phases alternent (anti-liant, haut de bande) ; en **k = π/2a**, Re ψ = + 0 − 0 + (non liant,
au niveau de Fermi pour 1 électron par H). Le COOP H–H est positif sous E_F et négatif au-dessus.

**Test de non-régression des fiches.** `tests/run_tp.sh` relance les commandes des six fiches sur une copie des
exemples (rien n'est écrit dans le dépôt), puis `tests/check_tp.py` compare 106 valeurs aux corrigés « Pour
l'enseignant » : énergies, gaps et leur nature, PDOS, COOP, fat bands. Environ 1 min 30 ; code de sortie non nul en
cas d'écart. À lancer après toute modification du code ou des paramètres :

```bash
EHT_PYTHON=$(which python) tests/run_tp.sh       # un Python avec ASE et numpy
```

## Lire la page

- **Graphes** : l'axe des énergies est commun à tous les panneaux. La molette zoome, les cases de légende
  masquent ou affichent les courbes, et le bouton « SVG » exporte un panneau pour un rapport.
- **Clic sur une bande** : elle devient la bande de la galerie (trait noir épais). Ses points k sont marqués par
  des ronds blancs.
- **Galerie** : choisir la direction de vue (a, b, c, x, y, z), la supermaille et la taille des lobes. Un clic
  sur une vignette affiche ses coefficients dans le tableau.
- **Zone de Brillouin** : première zone (cellule de Wigner-Seitz du réseau réciproque, calculée dans la page),
  points spéciaux, chemin des bandes en orange et tableau des coordonnées réduites. Le survol de la structure
  de bandes place un cercle bleu sur le point k correspondant. Absente pour les systèmes 1D et 2D.

## Conventions

- Fonction de Bloch : ψ_nk(r) = Σ_R e^{+2iπ k·n} Σ_μ c_μ φ_μ(r − τ_μ − R), avec les c_μ imprimés par bind. Le
  signe de la phase a été vérifié numériquement sur une chaîne H₂ asymétrique.
- Sur chaque atome de la maille n, on dessine Re[c_μ e^{2iπ k·n}], après avoir fixé la phase globale pour que le
  plus grand coefficient soit réel et positif. Pour les niveaux dégénérés, le mélange entre partenaires est
  arbitraire.
- DOS : bâtons de bind ×2 (spin), élargis par des gaussiennes normalisées. ∫ jusqu'à E_F = nombre d'électrons
  (contrôle affiché dans « Données et conventions »).
- COOP : convention de bind, par liaison, égale à la **moitié** de la population de recouvrement de Mulliken.
  HP < 0 pour une interaction liante : on trace −HP.
- LOBSTER : E_F de LOBSTER aligné sur E_F de l'eHT. Les échelles d'énergie diffèrent, donc on ne compare que
  les tendances. Par fichier, la page garde la courbe « Average » et les 7 liaisons de plus grande |intégrale à
  E_F|, une par paire d'éléments et par distance. Spin polarisé : somme des deux spins.
- COBI (Crystal Orbital Bond Index, LOBSTER ≥ 4.1 ; Müller *et al.*, *J. Phys. Chem. C* 2021, 125, 7959) :
  positif pour une interaction liante, tracé sans changement de signe (comme pymatgen). ICOBI ≈ 1 pour une
  liaison covalente simple, proche de 0 pour une interaction ionique. Lecture vérifiée sur des fichiers LOBSTER
  réels (données de test de LobsterPy : K₃Sb, NaCl, CdF₂, spin polarisé) : l'ICOBI à E_F tiré de `COBICAR`
  redonne celui d'`ICOBILIST.lobster` ; de même pour `COHPCAR` / `ICOHPLIST`. Les fichiers `.gz` sont à
  décompresser d'abord (`gunzip -k`).

## Architecture du code

| Fichier | Rôle |
|---|---|
| `src/m_util.f90` | précision, chaînes, lecture de fichiers, inverse 3×3 |
| `src/m_bindout.f90` | lecture de `.out` (structure, orbitales, DOS, COOP, E_F) et de `.band` |
| `src/m_kruns.f90` | entrée bind « points k choisis », lancement de bind, lecture des coefficients |
| `src/m_lobster.f90` | lecture de `COHPCAR.lobster` / `COOPCAR.lobster` / `COBICAR.lobster` |
| `src/m_json.f90` | écriture JSON minimale |
| `src/ehtview.F90` | programme principal : options, axe des k, élargissement, écriture de la page |
| `share/ehtview_template.html` | page (HTML + CSS + JS), les données sont insérées à la place de `/*__EHTVIEW_DATA__*/` |
| `scripts/eht-run` | enchaînement poscar2bind.py → bind → ehtview (bash) |
| `scripts/eht-gui`, `share/eht_gui.html` | serveur local (Python, bibliothèque standard) et sa page |
| `tests/run_tp.sh`, `tests/check_tp.py` | test de non-régression : calculs des fiches TP comparés aux corrigés |

## Limites connues

- Orbitales f : non dessinées. Orbitales d : dessin schématique.
- Grosses mailles : la sortie « fat » de bind grossit comme N_k × N_orb². Au-delà de 3·10⁷ valeurs, les fat bands
  sont abandonnées avec un avertissement. Pour KC8 (72 orbitales, 391 points k) : 45 Mo, 26 s la première fois,
  6 s ensuite.
- COBI à plusieurs centres (`cobiBetween` avec 3 atomes ou plus) : étiquettes lues d'après le lecteur de pymatgen,
  **non vérifié** sur un vrai fichier ; COBI des orbitales de fragments (LCFO) : non pris en charge.
- `K points auto` et calculs de Walsh de bind : non pris en charge.
- Calculs moléculaires (`Molecular`) : non testés.
- `eht-run` est un script bash : macOS et Linux (sous Windows, passer par WSL).
- `eht-gui` : testé par ses requêtes et sous jsdom, **pas encore dans un vrai navigateur**. Un seul utilisateur à
  la fois est prévu (un poste par étudiant) ; deux calculs du même nom ne peuvent pas tourner ensemble.

## Licence

BSD 2-clauses (comme YAeHMOP), voir `LICENSE`.

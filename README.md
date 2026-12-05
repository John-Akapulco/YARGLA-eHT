# yargla-eht : visualiser bandes, DOS, COOP/COHP et orbitales cristallines (Hückel étendu)

[![Licence : BSD-2-Clause](https://img.shields.io/badge/licence-BSD--2--Clause-blue.svg)](LICENSE)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96.svg?logo=fortran&logoColor=white)](src/)
[![tests](https://github.com/John-Akapulco/YARGLA-eHT/actions/workflows/tests.yml/badge.svg)](https://github.com/John-Akapulco/YARGLA-eHT/actions/workflows/tests.yml)

> **YARGLA-eHT** : *Yet Another Resource for Grasping LCAO Approaches*. Environnement d'enseignement des interactions orbitalaires par la méthode de Hückel étendue,
> des molécules aux solides : `yargla-eht` (ci-dessous), l'interface web `eht-gui` et l'outil Hückel π (`/huckel`).
> Concepteur : Gilles Frapper (IC2MP, UMR 7285 CNRS – Université de Poitiers).

`yargla-eht` est un petit programme **Fortran 2018** qui lit les sorties du programme `bind` de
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
  accompagnée du tableau des coefficients. Le menu « Dessin » montre par défaut l'**orbitale de Bloch** : l'orbitale de
  la maille de la bande en Γ, répétée avec la phase e^{2iπk·n} (image des manuels : σg, σu de la chaîne H₂), et la
  décomposition de l'orbitale cristalline sur ces sommes de Bloch (chaîne H₂ alternée, bande 1 à k = ¼ : 96 % σg) ;
  « orbitale cristalline » dans le même menu ;
- la **zone de Brillouin** (3D, orientable à la souris) avec les points spéciaux et le chemin des bandes.

La page de résultats existe en **français et en anglais américain** (petits drapeaux en haut à droite) ; les
pages du serveur `eht-gui` existent aussi en espagnol, en arabe et en chinois simplifié (voir
[Langues de l'interface](#langues-de-linterface)). Le choix est mémorisé par le navigateur ; à la première visite,
la langue suit celle du navigateur.

Le programme est destiné aux étudiants de Master : environ 3 000 lignes de Fortran commentées en français, un
module par tâche, un Makefile d'une quarantaine de lignes, et une page HTML en JavaScript pur.

## Contenu du dépôt

| Dossier | Contenu |
|---|---|
| `src/`, `share/`, `Makefile` | le programme `yargla-eht` (Fortran), le modèle de page HTML et les pages du serveur |
| `install.sh` | installation automatique (bind, yargla-eht, environnement Python) |
| `scripts/eht-run` | une commande : structure → entrée → bind → page HTML |
| `scripts/eht-gui` | interface dans le navigateur : préparer, lancer et retrouver les calculs ; espaces personnels, Hückel π, Walsh |
| `scripts/poscar2bind.py` | POSCAR / CIF / xyz → entrée bind 0D, 1D, 2D ou 3D (k-points, chemin de bandes, PDOS, COOP/HP, fragments) |
| `scripts/bind2csv.py` | sorties bind → fichiers CSV et figure matplotlib (sans navigateur) |
| `scripts/walsh_scan.py`, `scripts/gen_sto_table.py`, `scripts/i18n_extract.py` | diagrammes de Walsh, table des orbitales de Slater, textes à traduire |
| `yaehmop_react/` | paquet Python : descripteurs de réactivité EHT au-dessus de bind (Löwdin, Wiberg/Mayer, Fukui, dual, DFT conceptuelle, polarisabilités, superdélocalisabilités, solides) ; voir [yaehmop_react/README.md](yaehmop_react/README.md) |
| `examples/` | six TP sur les solides (chaîne H, fluor cubique, diamant, Na, Si, graphite), fragments (molécules et CO/Ni(100)), graphène 2D et TP Hückel π, avec fiches et résultats attendus |
| `tests/` | tests de non-régression (fiches TP, 0D/1D/2D, fragments, Hückel π, isosurfaces, affichage dans Chrome) |
| `deploy/` | mise en ligne sur un serveur (systemd, nginx/Apache, sauvegardes) |

## Installation

**Installation automatique (macOS, Linux Debian/Ubuntu/Fedora)** : `./install.sh` installe les outils manquants,
compile `bind` (YAeHMOP) et `yargla-eht`, crée un environnement Python `.venv` et écrit `eht-env.sh`
(`source eht-env.sh` pour utiliser `eht-run` et `eht-gui`). Les étapes manuelles ci-dessous détaillent la même chose.

Trois briques : `bind` (le calcul, en C), `yargla-eht` (Fortran) et les scripts Python.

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
  ils sont interactifs et `yargla-eht` / `bind2csv.py` les remplacent.

### 2. Compiler `yargla-eht`

Il faut `gfortran` (version 9 ou plus).

```bash
# gfortran par conda (c'est ce qui a été fait ici : environnement « eht », gfortran 16.2)
conda create -n eht -c conda-forge gfortran make
cd YARGLA-eHT
conda run -n eht make          # -> bin/yargla-eht ; le modèle HTML est share/yargla_eht_template.html
```

Le chemin du modèle HTML est inscrit dans l'exécutable à la compilation. Si on déplace le dossier, il faut
recompiler, ou définir `EHTVIEW_TEMPLATE=/chemin/yargla_eht_template.html`.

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

La **page d'accueil** (http://127.0.0.1:8765/) présente la méthode, le démarrage rapide, les exemples tout faits (24) et les fiches de TP
(bouton « Fiche » : la fiche affichée dans la page) et la documentation. On s'y connecte **en haut à droite**, ou l'on
crée son espace (« Créer mon espace » : nom, prénom, promotion L3, M1, M2 ou autre en texte libre, login, mot de passe
de 8 caractères au moins). Une fois connecté, on arrive sur **sa page** (`/espace`) : « Nouveau calcul » (formulaire
vide, ou parti d'un exemple ou d'un de ses fichiers), éditeur de fichiers, ses calculs et ses fichiers ; sur
l'accueil, chaque exemple propose alors « Ouvrir dans le formulaire » (structure, paramètres ajustés et réglages de la
fiche déjà en place). Le formulaire (`/calcul`, `/calcul?ex=graphite`) et la page de l'utilisateur demandent d'être
connecté : sinon, retour à l'accueil.
Sous l'éditeur de coordonnées du formulaire, **« Enregistrer dans mon espace »** garde la structure telle qu'elle
est (exemple chargé puis modifié, fichier ou texte collé) sous le nom choisi ; l'extension suit le format (.POSCAR,
.cif, .xyz) et, pour un XYZ, les vecteurs de répétition des champs a, b sont écrits sur la ligne de commentaire
(`vectors="…"`). La structure est vérifiée par ASE avant l'enregistrement ; un nom déjà pris est refusé.

**Calculs et données par utilisateur.** Chaque calcul est rangé dans `eht_utilisateurs/<login>/calculs/<nom>/` ;
un utilisateur ne voit et n'ouvre que ses calculs et ses fichiers (et les exemples). **Administrateurs** : les logins
listés dans `eht_utilisateurs/admins.txt` (un par ligne, `#` pour un commentaire, relu à chaque requête ; on crée
d'abord le compte sur l'accueil, puis on ajoute son login). La page `/admin` leur montre les comptes (promotion, nom,
prénom, login, date de création, nombre de fichiers et de calculs, dernière activité) et, pour chacun, ses fichiers
(lecture) et ses calculs (pages) ; ils peuvent changer un mot de passe (l'utilisateur est déconnecté) et supprimer un
fichier, un calcul ou un compte (sauf le leur). Une suppression **déplace** dans `eht_utilisateurs/.corbeille/<login>/`
(daté ; la fiche d'un compte supprimé part avec ses données dans `compte_supprime.json`) : rien n'est détruit. Les
calculs du dossier commun (`--workdir`, d'avant les espaces) et des dossiers `--scan` ne sont visibles que des
administrateurs.

**Enseignants et administration pédagogique.** Un utilisateur demande le statut d'enseignant depuis « Mon espace »
(adresse électronique, message) ; la demande apparaît en tête de `/admin`, où un administrateur la valide ou la refuse
(un courriel rédigé s'ouvre alors dans sa messagerie : le serveur n'envoie pas de courriel) ; il peut aussi donner ou
retirer le statut depuis la fiche d'un compte. Rôle « enseignant » dans `comptes.json` ; un administrateur est aussi
enseignant. La page `/enseignant` règle ce que voient les étudiants (et les visiteurs) : exemples tout faits visibles
(raccourci « un exemple type par module »), molécules du TP Hückel et modèles du constructeur, éléments de corrigé des
fiches. Réglages dans `eht_utilisateurs/pedagogie.json` ; le serveur les applique (liste et ouverture des exemples,
éditeur, fiches), la page `/huckel` filtre ses menus. Enseignants et administrateurs voient toujours tout.

**Éditeur et espaces personnels** (http://127.0.0.1:8765/editeur). On ouvre un fichier de structure (POSCAR,
CIF, xyz) ou de paramètres eHT : ceux des exemples, les paramètres standard d'`eht_parms.dat` (on n'en extrait que les
éléments voulus, ce qui donne un `.parms` utilisable par `--params`) ou ceux de son espace. On le modifie dans
l'éditeur de texte, puis on l'enregistre **obligatoirement sous un autre nom** dans son espace personnel :
l'original n'est jamais modifié, un fichier existant n'est jamais écrasé, et le contenu doit être lisible (ASE pour
une structure, lecteur de `--params` pour des paramètres). Pour enregistrer, il faut être connecté (voir plus haut).
Les espaces sont dans
`eht_utilisateurs/<login>/`, à côté du dossier des calculs (option `--users`). Les comptes sont dans
`eht_utilisateurs/comptes.json` (droits 600), avec les mots de passe hachés (PBKDF2-SHA256, sel aléatoire, jamais
en clair). La session tient dans un cookie `HttpOnly` et se perd quand le serveur redémarre. Un fichier de l'espace
s'utilise dans un calcul par le lien « calculer » (`/calcul?mine=<fichier>`) : une structure va dans la carte 1,
des paramètres dans « Paramètres eHT ajustés ».

On charge un POSCAR, un CIF ou un xyz (ou un exemple du menu « Exemples (TP)… »), éventuellement un fichier de paramètres eHT ajustés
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
affiche le journal, puis donne le lien vers la page yargla-eht. Les calculs sont rangés dans `./eht_calculs/NOM/`
(option `--workdir`) et restent accessibles dans la liste « Calculs déjà faits ».

Le serveur n'utilise que la bibliothèque standard de Python et n'écoute que sur `127.0.0.1` : il n'est pas
joignable depuis un autre ordinateur, sauf derrière un proxy HTTPS (voir [Mise en ligne](#mise-en-ligne)).
Options : `--port 8765`, `--workdir DOSSIER`, `--users DOSSIER`, `--scan DOSSIER`, `--no-browser`, et pour la
mise en ligne `--https` (cookie `Secure`), `--signup open|code|closed` (code dans `EHT_SIGNUP_CODE`),
`--max-jobs 4` (calculs simultanés, les autres attendent), `--contact ADRESSE`.

### Une commande : `eht-run`

```bash
scripts/eht-run POSCAR                                   # -> ./NOM_eht/NOM_view.html, ouverte à la fin
scripts/eht-run -n diamant diamond.POSCAR --cohp --kspacing 0.2
scripts/eht-run -v "-sigma 0.3 -nomid" --csv KC8.cif --primitive --cohp
```

Les options d'eht-run se placent **avant** la structure (`-n NOM`, `-d DOSSIER`, `-v "options de yargla-eht"`,
`--csv`, `--no-open`) ; tout ce qui suit la structure va à `poscar2bind.py`. Si l'entrée bind n'a pas changé,
bind n'est pas relancé. Programmes utilisés : `EHT_PYTHON` (défaut `python3`, doit avoir ASE), `EHT_BIND`
(défaut : `bind` du PATH, sinon `~/codes/yaehmop/tightbind/build/bind`), `EHT_VIEW` (défaut `bin/yargla-eht`).

### Étape par étape

```bash
export EHT_BIND=~/codes/yaehmop/tightbind/build/bind     # sinon yargla-eht cherche « bind » dans le PATH

python scripts/poscar2bind.py POSCAR --cohp -o phase.bind   # entrée bind (+ phase.bind.meta.json)
$EHT_BIND phase.bind                  # le calcul principal (DOS, COOP, bandes)
bin/yargla-eht phase.bind                # -> phase_view.html
open phase_view.html                  # macOS ; xdg-open sous Linux

python scripts/bind2csv.py phase.bind --fermi-zero   # facultatif : CSV + phase.png/.pdf
```

Exemple complet sur le diamant : `cd examples/03_diamant && python ../../scripts/poscar2bind.py diamant.POSCAR --cohp -o
diamant.bind`, puis les mêmes commandes.

Options principales de `poscar2bind.py` (`--help` pour la liste complète) :

| Option | Rôle (défaut) |
|---|---|
| `--dim auto\|0\|1\|2\|3` | périodicité : cristal 3D, couche 2D, chaîne 1D, molécule 0D. `auto` : une direction de la maille est non périodique si la structure y laisse un vide ≥ `--vacuum` (6 Å) ; un fichier sans maille (xyz…) est une molécule |
| `--periodic ab` | directions périodiques imposées (`ab`, `c`, `abc`, `none`…), prioritaire sur `--dim` |
| `--kspacing 0.30` / `--kmesh N1 N2 N3` | grille de k (KSPACING façon VASP, 2π inclus), réduite par renversement du temps seulement. En 1D/2D, `--kmesh` accepte aussi un nombre par direction périodique |
| `--primitive` | maille primitive standard (spglib ; la version 2.7 est refusée) |
| `--charge Q` | charge de la maille |
| `--path 'GXMG,RX'` / `--no-band` / `--band-npts 30` | chemin de bandes (défaut : chemin automatique d'ASE) |
| `--pdos element-l\|orbital\|element\|atom\|none` | projections de DOS (`orbital` : s, p_x, p_y, p_z… séparés) |
| `--fragments auto\|7-8\|C,O;Ni`, `--fragment-charges 0,0` | analyse par fragments (section `FMO` de bind), voir plus bas |
| `--params FICHIER` | paramètres eHT propres à certains éléments, au format `eht_parms.dat` (écrits dans l'entrée bind, section `Parameters`) |
| `--bond-scale 1.20` / `--rcut R` | liaisons retenues pour le COOP : d < 1,2 × (r_cov A + r_cov B), ou d < R |
| `--cohp` | ajoute les populations de Hamilton (−HP ≈ −COHP) |
| `--rcut-overlap 12` | portée (Å) des recouvrements ; garder ≥ 12 Å pour K, Cs… |

**Systèmes 0D, 1D et 2D.** Les vecteurs de réseau de bind sont les directions périodiques, dans l'ordre a, b, c
(`--periodic bc` : vecteurs 1 = b, 2 = c). Les coordonnées restent celles du fichier, mais la couche, la chaîne ou
la molécule est « déroulée » le long des directions non périodiques pour ne pas être coupée par le bord de la
maille. En 0D, l'entrée porte le mot-clé `Molecular`, sans `Lattice`, points k ni bandes ; la page montre alors les
orbitales moléculaires, la DOS (niveaux élargis) et le COOP. Une couche calculée en 3D avec beaucoup de vide donne
le même résultat qu'en 2D (vérifié, voir `tests/check_dim.py`) : le 2D évite seulement les points k inutiles selon c.

Pièges de l'entrée bind à connaître si on l'écrit à la main : les extrémités des vecteurs de réseau (`&`) doivent
être les atomes de plus grand numéro ; dans les PDOS, la continuation `\` doit finir la ligne sans virgule avant ;
les lignes sont limitées à 2048 caractères.

`yargla-eht` lance lui-même deux à quatre petits calculs bind supplémentaires et les garde pour les fois suivantes :

| Fichier créé | Contenu | Relancé si… |
|---|---|---|
| `phase.korb.bind(.out)` | coefficients et matrice de charge aux points k de la galerie | l'entrée a changé |
| `phase.fat.bind(.out)` | matrice de charge le long du chemin de bandes (fat bands) | l'entrée a changé |
| `phase.frag.bind(.out, .FMO)` | orbitales des fragments isolés (si l'entrée a une section FMO) | l'entrée a changé |
| `phase.fco.bind(.out)` | orbitales cristallines de fragments aux points k de la galerie (solide) | l'entrée a changé |

Options :

```
-sigma S          largeur des gaussiennes de lissage (eV)          [0.15]
-de D             pas de la grille en énergie (eV)                  [0.02]
-smear M          DOS et COOP : tetra (tétraèdres) ou gauss        [tetra ; gauss en 0D]
-k LAB k1 k2 k3   ajoute un point k pour les orbitales (coordonnées réduites), ex. -k M 0.5 0.5 0
-nospecial        ne prend pas les points spéciaux du chemin
-nomid            n'ajoute pas les milieux des segments (k = π/2a…)
-noorb, -nofat    pas d'orbitales / pas de fat bands
-fatorb           fat bands par orbitale (C-px, C-py, C-pz…) au lieu de par couche (C-s, C-p)
-lobster F        ajoute COHPCAR.lobster ;  -lobcoop F : COOPCAR.lobster ;  -lobcobi F : COBICAR.lobster
-nofrag           pas d'analyse par fragments, même si l'entrée a une section FMO/FCO
-bind EXE  -template F  -o page.html
```

L'entrée bind doit contenir `orbital mapping` dans le bloc `Print` et la section `Average Properties` avec des
`K Points` explicites. Les fichiers écrits par `scripts/poscar2bind.py` respectent déjà ces conditions.

### Analyse par fragments (méthode des orbitales de fragments)

```bash
eht-run ethylene.xyz --fragments "1,3,4;2,5,6"          # molécule : CH2 + CH2
eht-run CO_Ni100.POSCAR --fragments auto --kmesh 10 10   # solide : Ni(100) | CO
```

`--fragments` découpe la structure en fragments. Avec `auto`, ce sont des groupes d'atomes liés, les liaisons
métal–non-métal étant coupées (molécule | surface, ligands | métal), et les atomes isolés d'un même élément forment un
seul fragment. Sinon, on donne des numéros d'atomes (`7-8`) ou des éléments (`C,O`), avec les fragments séparés par
`;` ; les atomes restants forment le dernier fragment. `--fragment-charges` fixe la charge de chaque fragment (0 par
défaut), d'où le nombre d'électrons qu'on lui attribue. `poscar2bind.py` écrit alors la section `FMO` de bind et une
DOS projetée sur chaque orbitale des fragments finis (`--fmo-pdos-max`, 40 orbitales au plus par fragment). Un
fragment fini coupé par le bord de la maille est d'abord recollé (translation de ses atomes par des vecteurs de
réseau, le cristal ne change pas).

`yargla-eht` lance deux petits calculs bind de plus (`.frag.bind` : orbitales des fragments isolés et leurs
coefficients ; pour un solide, `.fco.bind` : orbitales cristallines de fragments aux points k de la galerie). La
page ajoute un panneau selon le cas :

- **molécule** : diagramme d'interaction à la CACAO. Les orbitales des fragments isolés sont à gauche et à droite,
  celles de la molécule au centre, et un trait relie une OM à chaque orbitale de fragment qui y contribue au-delà
  d'un seuil réglable (part de Mulliken). Un tableau compare l'occupation de chaque orbitale de fragment, isolé et
  dans la molécule (donation, rétrodonation), et un clic sur une OM la dessine dans la galerie ;
- **solide** : DOS projetée sur les orbitales des fragments finis isolés (méthode de Hoffmann, *Solids and
  Surfaces*), avec occupations isolé → solide moyennées sur la zone de Brillouin, et diagramme d'interaction des
  orbitales cristallines de fragments (FCO) au point k choisi. Ce diagramme vaut aussi pour les fragments étendus.

**Dessin des orbitales de fragments.** Un clic sur un niveau d'une colonne de fragment le dessine sous le diagramme,
avec les mêmes réglages que la galerie (vue, lobes, hybrides s+p+d, isosurfaces de Slater) et la même rotation à la
souris. Molécule : l'orbitale du fragment isolé (OF), à côté de l'OM choisie au centre, avec la part de cette OF dans
l'OM. Solide : la FCO au point k du diagramme (phase de Bloch, supermaille de la galerie), l'orbitale du fragment
isolé pour un fragment fini, et l'orbitale cristalline choisie au centre. Les coefficients des FCO sont lus dans
la sortie de `.fco.bind` (bind les imprime, parties réelle et imaginaire, quand on demande `wave functions`).

Vérifié (`tests/check_frag.py`) : sommes des DOS projetées et des occupations, lignes des matrices de charge,
recollage d'une molécule coupée par le bord, calcul inchangé par l'ajout des fragments, et coefficients des FCO
(avec un seul fragment couvrant la maille, chaque FCO coïncide avec une orbitale cristalline aux 10 points k de la
galerie, coefficients complexes compris). Exemple commenté :
[`examples/07_fragments`](examples/07_fragments/README.md).

## Exemples pédagogiques

Le dossier [`examples/`](examples/README.md) contient six TP, du plus simple au plus riche, repris de
l'article d'Avery, Ludowieg, Autschbach et Zurek (*J. Chem. Educ.* 2018, 95, 331) : chaîne d'hydrogène, fluor
cubique hypothétique, diamant, sodium, silicium et graphite. Chaque fiche (`TP.md`) donne la commande, les
questions et, pour l'enseignant, les résultats attendus comparés à ceux de l'article. Trois dossiers s'y
ajoutent : `07_fragments` (orbitales de fragments, molécules et CO sur Ni(100)), `08_graphene` (couche 2D sans
vide) et `09_huckel` (TP Hückel π de la page `/huckel`).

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
python tests/check_dim.py                        # 0D, 1D, 2D et orientation des liaisons du COOP (~10 s)
python tests/check_frag.py                       # analyse par fragments : molécule, surface, cristal moléculaire
node tests/check_iso.js                          # isosurfaces : normalisation des Slater, signes, surfaces fermées
python tests/check_pages.py                      # pages ouvertes dans Chrome : erreurs JS, lobes et isosurfaces
```

`tests/check_iso.js` reprend le code des isosurfaces de la page : ∫ψ² = 1 pour chaque orbitale de Slater (s, p et
d double zêta), lobes + du côté du coefficient positif, et pour H₂O, l'éthylène et [FeH₆]⁴⁻ une surface fermée
pour chaque OM. `tests/check_pages.py` ouvre la page de H₂O et celle du diamant dans Chrome sans fenêtre (variable
`CHROME`, sinon Chrome ou Chromium cherché) et vérifie, case « isosurfaces » cochée ou non, qu'il n'y a pas d'erreur
JavaScript et que chaque vignette est dessinée (surfaces bleues et rouges comptées en pixels).
Sur macOS, `EHT_BROWSER=safari python tests/check_pages.py` fait le même test dans Safari (par `safaridriver`,
après avoir autorisé l'automatisation une fois : `sudo safaridriver --enable` dans un terminal, ou menu
Développement > Autoriser l'automatisation à distance).

`tests/check_dim.py` compare des calculs qui doivent coïncider : graphène 2D dans le plan (a, b) et dans le plan
(b, c), et en 3D avec du vide ; chaîne H 1D écrite par `poscar2bind.py` et chaîne écrite à la main ; benzène 0D
(`Molecular`) et benzène dans une boîte 3D au point Γ ; COOP moyen du diamant et COOP de chaque liaison seule.

## Lire la page

- **Graphes** : l'axe des énergies est commun à tous les panneaux. La molette zoome, les cases de légende
  masquent ou affichent les courbes, et le bouton « SVG » exporte un panneau pour un rapport.
- **Clic sur une bande** : elle devient la bande de la galerie (trait noir épais). Ses points k sont marqués par
  des ronds blancs.
- **Galerie** : choisir la direction de vue (a, b, c, x, y, z), la supermaille et la taille des lobes. Un clic
  sur une vignette affiche ses coefficients dans le tableau.
- **Isosurfaces des orbitales** : la case « isosurfaces (Slater) » trace ψ = ±t (bleu +, rouge −) avec les
  orbitales de Slater de `eht_parms.dat` (s, p, d double zêta), pour les molécules et les cristaux (supermaille et
  phase de Bloch). L'isovaleur est une fraction de max|ψ|. La table `const STO` du modèle de page est produite par
  `python3 scripts/gen_sto_table.py eht_parms.dat`. La case « orbitales hybrides (s+p+d) » réunit s, p et d de chaque atome en une seule
  fonction angulaire (parties radiales supposées égales) : représentation plus rapide.
- **Zone de Brillouin** : première zone (cellule de Wigner-Seitz du réseau réciproque, calculée dans la page),
  points spéciaux, chemin des bandes en orange et tableau des coordonnées réduites. Le survol de la structure
  de bandes place un cercle bleu sur le point k correspondant. Chaîne : segment [−π/a, π/a] ; couche : polygone
  plan (cellule de Wigner-Seitz du réseau réciproque b₁, b₂).
- **Bande interdite et masses effectives** (solides) : VBM et CBM le long du chemin (▲ ▼ sur les bandes), gap
  direct ou indirect, masse effective m* = ħ²/(2a) par ajustement E − E₀ = aΔk² + bΔk³ dans chaque direction du
  chemin qui part de l'extremum (comme VASPKIT, tâches 912-913). Un extremum hors du chemin peut échapper.
- **Molécule** : page propre (pas de bandes ni de zone de Brillouin). Diagramme d'OM (un trait par niveau,
  électrons ↑↓, HO, BV, écart), OM dessinées, étiquettes de symétrie numérotées (1a_g, 1b_3u…) dans le plus grand
  sous-groupe de D2h compatible avec les axes du fichier (conventions de Mulliken : z = axe C2 unique ; molécule
  plane : x perpendiculaire au plan). Avec des fragments : diagramme d'interaction en tête (trait plein :
  contribution majoritaire ; pointillés : minoritaire), dessins des fragments et de la molécule sous les colonnes ;
  glisser sur un dessin fait tourner tous les dessins, double-clic : vue initiale.

## Chaînes et couches sans vide

Une chaîne (1D) ou une couche (2D) se décrit par les atomes du motif et ses vecteurs de répétition, sans maille 3D ni
vide : fichier XYZ avec `vectors="ax ay az"` (1D) ou `vectors="ax ay az; bx by bz"` (2D) sur la ligne de
commentaire, ou option `--vectors` de `poscar2bind.py` (champs « vecteurs de répétition » du formulaire). bind
reçoit `Lattice 1` ou `2` et ces seuls vecteurs ; les points k ont 1 ou 2 composantes. Exemples :
`examples/01_chaine_H/H_chaine_2A.xyz`, `examples/08_graphene/graphene.xyz`. Un POSCAR avec du vide reste accepté
(détection automatique, `--dim`, `--periodic`).

## DOS et COOP : tétraèdres ou gaussiennes

- `-smear tetra` (défaut pour une chaîne, une couche ou un cristal) : méthode des tétraèdres (`src/m_tetra.f90`).
  Bandes et poids de chaque état (orbitale, liaison) interpolés linéairement entre les points k (segments en 1D,
  triangles en 2D, 6 tétraèdres par maille en 3D), puis intégrés exactement sur chaque intervalle d'énergie
  (Lehmann et Taut 1972, Blöchl 1994, sans correction). Les courbes sont nulles hors des bandes et les pics de van
  Hove restent aux bords. bind imprime les niveaux à chaque point k (`Print levels`, ajouté par `poscar2bind.py` ;
  sinon yargla-eht lance un calcul `.lev.bind`). Les bâtons de bind fusionnent les états de même énergie : chaque état
  reçoit la part de son bâton au prorata de son poids k. Un léger lissage gaussien (`-sigma`, 0,02 eV pour une
  chaîne, 0,1 eV sinon ; 0 = courbe brute) efface le hachage de l'interpolation, à aire constante.
- `-smear gauss` : DOS et COOP d'origine de YAeHMOP, bâtons de bind élargis par des gaussiennes (σ = 0,15 eV par
  défaut). Les pics de bord de bande sont tirés vers l'intérieur des bandes et les courbes débordent. Les fiches de
  TP l'utilisent (σ = 0,3 eV).
- Vérifié : ∫ DOS jusqu'à E_F = nombre d'électrons (chaîne H : 1,0001 ; graphène, diamant : 8,0000) et COOP
  intégrées identiques à celles de bind (diamant : 0,7846).
- Grilles de k minimales en mode KSPACING : 400 points pour une chaîne, 48 × 48 pour une couche.

## Hückel π (`/huckel`)

Page autonome (tout le calcul dans le navigateur, sans connexion) pour les systèmes π plans : constructeur au clic
(atomes à 120°, cycles à 5 et 6 accolés, fusion de deux molécules dessinées séparément par une liaison commune,
hétéroatomes N, N:, O, O:, O⁻, S, S:, F, Cl, B, 29 modèles), deux méthodes :

- **eHT π** : Hückel étendu restreint aux orbitales p_π (paramètres de `eht_parms.dat`), recouvrements de Slater
  calculés à la géométrie dessinée (intégration en coordonnées sphéroïdales ; C–C à 1,40 Å : S = 0,24430, formule
  analytique 0,24430), H_ij = 1,75 S_ij (H_ii + H_jj)/2, HC = SCE ;
- **Hückel simple** (méthode par défaut) : α, β, hétéroatomes α_X = α + h_X β, β_CX = k_CX β (Streitwieser 1961, tableau modifiable).

Résultats : niveaux et électrons, OM dessinées, charges π, indices de liaison de Coulson, énergie π et énergie de
délocalisation (référence : n/2 éthylènes), écart HO–BV, densités des orbitales frontières, valence libre.
Vérifié sur les valeurs de manuel (benzène 2β, butadiène 0,472β, naphtalène 3,683β, azulène 3,364β ; valence
libre du butadiène 0,838).

Aussi : énergie de résonance de Hückel d'un monocycle (comparé à la chaîne ouverte), moment dipolaire π, indices de
superdélocalisabilité de Fukui S<sup>élec</sup> et S<sup>nuc</sup>, panneau 4 « Propositions d'applications, exercices complémentaires » avec l'analyse de Woodward–Hoffmann (électrocyclisation d'une
chaîne ouverte ; orbitales frontières, règles de sélection et régiosélectivité de deux molécules séparées), OM en 3D
que l'on fait tourner, en lobes ou en isosurfaces (case « isosurfaces (Slater) » : ψ = Σ cᵢ pz(i) avec l'orbitale de
Slater 2p ou 3p de chaque élément, celle de l'eHT π ; en Hückel simple, les coefficients sont placés sur ces mêmes
orbitales ; code servi par `eht-gui` en `/eht_iso.js`, comme pour Walsh). Le menu « TP Hückel » contient les 51 molécules du TP (`examples/09_huckel/TP_Huckel.md` :
séquences pédagogiques des quatre sujets du polycopié de L3 PC et exercices complémentaires, avec corrigé) ; une
adresse `/huckel?tp=fulvene&tab=fukui` ouvre une molécule et un onglet. `tests/check_huckel.js` (Node et jsdom)
recalcule le corrigé et écrit `examples/09_huckel/resultats.json`.

### Descripteurs Hückel simple (panneau 5 et `scripts/huckel.py`)

Le panneau 5 de `/huckel` et la bibliothèque Python `scripts/huckel.py` (numpy ; matplotlib pour `--plot`, RDKit
facultatif pour l'entrée SMILES) calculent les mêmes descripteurs, avec les mêmes paramètres :

| Famille | Descripteurs |
|---|---|
| Énergies | x_i (ε = α + xβ), E_π, DE (référence : doubles liaisons et doublets localisés), DE/N_π, REPE de Hess–Schaad, écart HO–BV (en eV et λ avec β réglable), IP et EA (Koopmans) |
| Populations | coefficients, matrice densité P, densités q, charges nettes Q = Z − q, ordres de liaison p et ordre total 1 + p, valence libre F, moment dipolaire π |
| Réactivité locale | f⁻, f⁺, f⁰, descripteur dual Δf, superdélocalisabilités S_E, S_N, S_R, énergies de localisation de Wheland L⁺, L⁻, L·, polarisabilités atome-atome et liaison-liaison |
| Réactivité globale | χ, μ, η, S, ω (si α est donné), nucléophilie relative à l'éthylène |
| Radicaux | densité de spin (règle de Hund), multiplicité, couplages de McConnell a_H = Q ρ_C |
| Topologie | règle 4n + 2 et de Baird, couche fermée, dégénérescences, polynôme caractéristique, structures de Kekulé, indices de Hosoya et de Randić, énergie de graphe |

```
python scripts/huckel.py molecule.json --out results.json --csv tab --plot        # tableaux, JSON, CSV, figure
python scripts/huckel.py examples/09_huckel/molecules.json --key naphtalene        # catalogue de la page
python scripts/huckel.py --smiles "c1ccncc1" --alpha -6.6 --beta -2.7              # RDKit requis
```

Format d'entrée : `{"name", "atoms": ["C", "N:", …] ou [{"type"|"symbol", "h", "Z", "k", "x", "y"}], "bonds": [[i, j]
ou [i, j, k]] (à partir de 1), "charge", "n_pi"}` ; le format du catalogue de la page (`atomes`, `liaisons`) est
accepté. Niveaux dégénérés : les densités sont toujours moyennées sur le niveau entier (jamais un vecteur arbitraire).
Vérifications à chaque calcul : Σq = N_π, ΣQ = charge, P symétrique, P² = 2P en couche fermée.
`tests/test_huckel.py` vérifie les cas de manuel (éthylène, allyle, butadiène, benzène, pyridine, acroléine,
cyclobutadiène), les polarisabilités par différences finies et l'accord avec la page sur les 51 molécules du TP.

**Limites.** Modèle π seul ; recouvrement et répulsion électronique négligés. Les valeurs absolues dépendent des
paramètres h et k (et de α, β pour les grandeurs en eV) : seules les tendances relatives sont fiables. Exemple : le
moment dipolaire π de l'azulène vaut 6,5 D en Hückel contre ≈ 1 D mesuré (bon sens, transfert de charge très
surestimé). REPE : hydrocarbures neutres à couche fermée seulement ; polarisabilités : couche fermée seulement.

### Sujets d'étude (`/huckel/sujets`)

28 sujets pour la Licence, en six thèmes (énergies, populations, réactivité locale et globale, radicaux et RPE,
aromaticité et topologie) : une page de présentation (`/huckel/sujets`) et une page par sujet
(`/huckel/sujets/<clé>`) avec problématique, hypothèses, questions, mise en œuvre (les molécules s'ouvrent d'un clic
dans `/huckel?mol=<clé>&panel=desc`), résultats et analyse. `scripts/huckel_sujets.py` calcule chaque valeur citée
avec `scripts/huckel.py` et écrit `examples/09_huckel/sujets.json` et `molecules_sujets.json` (molécules dessinées par
`scripts/huckel_molecules.py`, numérotation usuelle) ; le relancer après tout changement de paramètres.

## Diagrammes de Walsh (`/walsh`)

Module « Diagrammes de Walsh : OM et géométrie moléculaire » (compte requis : chaque géométrie est un calcul bind).
On choisit une molécule (exemples : H₂O, AH₂, H₃⁺ (pliage 180° → 40°), (NiH₄)⁴⁻ (tétraèdre → plan carré, torsion D2d, comparer 18 et 16 électrons), CO₂, éthylène, H₂O₂, H₂, N₂, ou un fichier XYZ), on clique 2, 3 ou 4
atomes (distance, angle de valence, angle dièdre), puis on donne la valeur de départ, la valeur d'arrivée et le nombre
de points (61 au plus).

- **Géométries.** Les deux parties de la molécule bougent chacune de la moitié : écartement le long de la liaison,
  rotation des deux bras autour du sommet, ou rotation des deux moitiés autour de la liaison centrale. Ce déplacement
  symétrique garde les éléments de symétrie qui échangent les deux parties. Un atome d'un cycle bouge seul ; une
  torsion autour d'une liaison de cycle est refusée.
- **Repère.** Toutes les géométries sont tournées dans un repère commun : les axes C₂ et les plans miroirs d'une
  géométrie quelconque du chemin tombent sur x, y et z.
- **Calcul.** `scripts/walsh_scan.py` enchaîne poscar2bind, bind et yargla-eht pour chaque géométrie, avec un gabarit
  réduit aux données. Il ajoute le groupe ponctuel complet (pymatgen `PointGroupAnalyzer`, sans spglib). Pour H₂O
  sur 19 points, le calcul prend environ 1 s.
- **Courbes.** Les OM sont classées dans le groupe du chemin, c'est-à-dire le plus grand sous-groupe de D2h de la
  géométrie quelconque. Un niveau dégénéré est projeté sur chaque représentation. Dans chaque représentation, la
  n-ième OM d'un point est reliée à la n-ième du point suivant (règle de non-croisement).
- **Étiquettes.** Aux extrémités, et pour l'OM choisie à chaque point, les étiquettes sont données dans le groupe
  propre de la géométrie. Les molécules linéaires reçoivent les noms D∞h ou C∞v (σg⁺, πu…). Pour un groupe non
  abélien (D3h, D2d…), les étiquettes sont dans son plus grand sous-groupe de D2h.
- **Deux pages.** La page du module montre « Lancer le calcul et visualiser le diagramme de Walsh et les orbitales »
  au-dessus de « Molécule et paramètre de distorsion ». Le calcul ouvre une page dédiée (adresse `#diagramme`, bouton
  « Précédent » du navigateur) : « Diagramme de Walsh » à gauche, « Orbitale le long du chemin » à droite.
- **Orbitales.** L'OM choisie est dessinée au point courant du chemin, en orbitales hybrides s+p+d (par défaut), en
  lobes ou, au choix, en surfaces ψ = ±t calculées avec les orbitales de Slater de `eht_parms.dat`
  (isovaleur réglable). Le code des isosurfaces est celui de la page des résultats : `eht-gui` le sert en
  `/eht_iso.js`, extrait du gabarit `share/yargla_eht_template.html` (une seule source, utilisée aussi par
  `/huckel`). Page ouverte hors du serveur : option masquée.
- **Énergie totale.** La courbe du bas trace, pour le nombre d'électrons choisi, la somme des énergies des OM
  occupées. Elle peut aussi tracer l'énergie de la HO (règle de Walsh).
- **Pyramidalisation.** On clique l'atome central puis les trois atomes liés. Les trois liaisons s'inclinent ensemble
  hors du plan des trois atomes, d'un angle compté depuis ce plan (0° : plan), en gardant leurs longueurs et leurs
  azimuts. Exemples : NH₃ et BH₃, de 0° à 40°.
- **Groupe complet.** Quand le chemin entier a un groupe non abélien reconnu (C3v, D3h, D3, D3d, D2d, Td), les courbes
  sont classées dans ce groupe, et un niveau e ou t compte pour 4 ou 6 électrons. Aux extrémités et aux points
  particuliers (triangle équilatéral de H₃⁺ à 60°), les étiquettes de ce groupe s'affichent entre parenthèses.
- **Limites de l'eHT.** La méthode n'a ni répulsion entre noyaux ni répulsion électronique explicite. Elle ne donne
  donc pas de longueurs de liaison (la somme des énergies de H₂ diminue jusqu'aux courtes distances). Avec les
  paramètres de bind (Hij pondérés), la somme des énergies de H₂O (8 électrons) est minimale à 180° et presque plate
  entre 140° et 180°. Avec les Hij non pondérés de Hoffmann (1963), le minimum est vers 150°. NH₃ reste plan avec les
  deux formules : la stabilisation de la HO 2a₁ (−0,37 eV à 20°) ne compense pas la montée du niveau 1e. L'argument
  de Walsh se lit donc sur la HO (choix « énergie de la HO »). Les tendances des OM
  restent la matière de l'analyse.

## Mise en ligne

Pour ouvrir YARGLA-eHT aux étudiants sur un serveur (HTTPS, inscription sur code, file d'attente des calculs,
page « Données personnelles »), voir [`deploy/README.md`](deploy/README.md). Le dossier `deploy/` contient le script
d'installation, le service systemd, les configurations nginx et Apache, la sauvegarde et un modèle de demande à la DSI.

## Langues de l'interface

Les pages du serveur (`eht-gui`) existent en français, anglais, espagnol, arabe (de droite à gauche) et chinois
simplifié ; le choix (boutons FR · EN · ES · AR · 中文) est gardé dans le navigateur. Le français et l'anglais sont
écrits dans les pages ; les trois autres langues viennent de `share/i18n/{es,ar,zh}.json`, dont la clé est le texte
anglais. `share/i18n.js` applique la langue (blocs `data-l="en"`, fonction `tr()`, titre d'onglet). Un texte absent
d'un dictionnaire s'affiche en anglais. Les fiches de cours (markdown) restent en français.

Après une modification des textes anglais d'une page :

```sh
python3 scripts/i18n_extract.py --check es    # réécrit share/i18n/source.json et liste les clés à traduire
```

Une page de résultats ouverte comme fichier, hors du serveur, ne propose que le français et l'anglais.

## Conventions

- Fonction de Bloch : ψ_nk(r) = Σ_R e^{+2iπ k·n} Σ_μ c_μ φ_μ(r − τ_μ − R), avec les c_μ imprimés par bind. Le
  signe de la phase a été vérifié numériquement sur une chaîne H₂ asymétrique.
- Sur chaque atome de la maille n, on dessine Re[c_μ e^{2iπ k·n}], après avoir fixé la phase globale pour que le
  plus grand coefficient soit réel et positif. Pour les niveaux dégénérés, le mélange entre partenaires est
  arbitraire.
- DOS : bâtons de bind ×2 (spin), intégrés par tétraèdres ou élargis par des gaussiennes normalisées (voir plus
  haut). ∫ jusqu'à E_F = nombre d'électrons (contrôle affiché dans « Données et conventions »).
- COOP : valeur moyenne par liaison, égale à la population de recouvrement de Mulliken de la liaison (diamant :
  0,7846). `poscar2bind.py` écrit chaque liaison avec le vecteur de maille orienté comme bind l'attend : sinon bind
  compte pour zéro les liaisons d'un même groupe (`which`) dont le vecteur est « négatif », à part la première
  (défaut de `gen_avg_COOPs` dans `COOP_stuff.c`). Les entrées écrites avant le 29/11/2026 sont concernées.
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
| `src/m_frag.f90` | analyse par fragments : section FMO/FCO de l'entrée, orbitales de fragments (énergies, coefficients), occupations, fichier `.FMO`, matrices FCO |
| `src/m_tetra.f90` | méthode des tétraèdres : niveaux par point k, grille complète, simplexes, poids d'intégration exacts |
| `src/m_lobster.f90` | lecture de `COHPCAR.lobster` / `COOPCAR.lobster` / `COBICAR.lobster` |
| `src/m_json.f90` | écriture JSON minimale |
| `src/yargla_eht.F90` | programme principal : options, axe des k, élargissement, écriture de la page |
| `share/yargla_eht_template.html` | page (HTML + CSS + JS), les données sont insérées à la place de `/*__EHTVIEW_DATA__*/` (marqueur et variable `EHTVIEW_TEMPLATE` gardent l'ancien nom du programme) |
| `scripts/eht-run` | enchaînement poscar2bind.py → bind → yargla-eht (bash) |
| `scripts/eht-gui`, `share/eht_home.html`, `share/eht_gui.html`, `share/eht_editor.html`, `share/eht_space.html` | serveur (Python, bibliothèque standard), page d'accueil, formulaire, éditeur et espaces personnels |
| `share/eht_admin.html`, `share/eht_teacher.html`, `share/eht_privacy.html`, `share/eht_author.html` | pages `/admin`, `/enseignant`, données personnelles et auteur |
| `share/eht_huckel.html` | page `/huckel` : constructeur de systèmes π, eHT π et Hückel simple (calcul dans la page) |
| `scripts/huckel.py` | Hückel simple en Python : descripteurs, JSON, CSV, figure, entrée SMILES |
| `share/eht_huckel_sujets.html`, `scripts/huckel_sujets.py`, `scripts/huckel_molecules.py` | sujets d'étude `/huckel/sujets` et leurs données calculées |
| `share/eht_walsh.html`, `scripts/walsh_scan.py` | page `/walsh` et calcul bind des géométries du balayage |
| `share/i18n.js`, `share/i18n/`, `scripts/i18n_extract.py` | langues des pages du serveur |
| `tests/run_tp.sh`, `tests/check_tp.py` | test de non-régression : calculs des fiches TP comparés aux corrigés |
| `tests/check_dim.py` | test 0D / 1D / 2D de `poscar2bind.py` et de l'orientation des liaisons du COOP |
| `tests/check_frag.py` | test de l'analyse par fragments (éthylène, CO/Ni(100), cristal de N₂) |
| `tests/check_huckel.js` | recalcul du corrigé du TP Hückel π (Node et jsdom) |
| `tests/test_huckel.py` | test de `scripts/huckel.py` : cas de manuel, différences finies, accord avec la page |
| `tests/check_iso.js` | test des isosurfaces des orbitales (Node) |
| `tests/check_pages.py` | test d'affichage des pages de résultats dans Chrome sans fenêtre |

## Limites connues

- Orbitales f : non dessinées. Orbitales d : les d d'un atome sont réunies en une seule fonction angulaire, dessinée en vraie forme (surface |f(θ,φ)|).
- Grosses mailles : la sortie « fat » de bind grossit comme N_k × N_orb². Au-delà de 3·10⁷ valeurs, les fat bands
  sont abandonnées avec un avertissement. Pour KC8 (72 orbitales, 391 points k) : 45 Mo, 26 s la première fois,
  6 s ensuite.
- COBI à plusieurs centres (`cobiBetween` avec 3 atomes ou plus) : étiquettes lues d'après le lecteur de pymatgen,
  **non vérifié** sur un vrai fichier ; COBI des orbitales de fragments (LCFO) : non pris en charge.
- `K points auto` et calculs de Walsh de bind : non pris en charge.
- Fragments : le diagramme d'interaction place le premier fragment à gauche et tous les autres à droite. La
  composition des orbitales de fragments affichée est approchée (c² normés, sans recouvrement). En mode `FMO`, les
  orbitales d'un fragment **étendu** sont celles des seuls atomes de la maille : la DOS n'est pas projetée dessus, et
  seul le diagramme FCO a un sens pour lui. Les COOP entre orbitales de fragments (`FMO` dans la section `COOP` de
  bind) ne sont pas encore écrits par `poscar2bind.py`.
- 0D (`Molecular`) : testé sur H₂O et le benzène. La zone de Brillouin n'est dessinée qu'en 3D.
- `eht-run` est un script bash : macOS et Linux (sous Windows, passer par WSL).
- `eht-gui` : testé par ses requêtes et sous jsdom, **pas encore dans un vrai navigateur**. Au plus `--max-jobs`
  calculs tournent en même temps (4 par défaut), les autres attendent ; deux calculs du même nom
  ne peuvent pas tourner ensemble.
- Espaces personnels : le serveur n'écoute que sur 127.0.0.1 ; en ligne, il n'est joignable qu'à travers le proxy
  HTTPS de `deploy/`. Les comptes séparent les fichiers des étudiants ; ils ne remplacent pas les comptes du système. Un
  étudiant ne peut ni supprimer ni renommer ses fichiers, ni changer lui-même son mot de passe : c'est un
  administrateur qui le fait (page `/admin`). Les sessions sont en mémoire : un redémarrage du serveur déconnecte
  tout le monde.

## Licence

BSD 2-clauses (comme YAeHMOP), voir `LICENSE`.

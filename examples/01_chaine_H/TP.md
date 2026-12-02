# TP 1 : la chaîne d'hydrogène

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, fig. 5 et SI §8 ; R. Hoffmann, *Solids and
Surfaces* (1988), chapitre 1.

## Objectif

Comprendre une bande à partir d'**une seule orbitale 1s par maille** : l'orbitale de Bloch, sa phase selon k,
pourquoi l'énergie monte de k = 0 à k = π/a, et ce que mesure un COOP.

## Lancer

Deux fichiers d'entrée sont fournis. Ils sont écrits à la main, car le système est périodique dans une seule
direction (`poscar2bind.py` ne traite que les cristaux 3D).

| Fichier | a | COOP |
|---|---|---|
| `H_chaine.bind` | 1 Å (l'article) | COOP et −HP entre 1ᵉʳˢ voisins (maille `1 0 0`) et 2ᵉˢ voisins (maille `2 0 0`) |
| `H_chaine_2A.bind` | 2 Å | COOP entre 1ᵉʳˢ voisins |

```bash
bind H_chaine.bind && ../../bin/yargla-eht H_chaine.bind -smear gauss -sigma 0.1 && open H_chaine_view.html
bind H_chaine_2A.bind && ../../bin/yargla-eht H_chaine_2A.bind -smear gauss -sigma 0.3 && open H_chaine_2A_view.html
```

(`bind` : l'exécutable compilé, par exemple `~/codes/yaehmop/tightbind/build/bind`.) La bande de la chaîne à
1 Å va jusqu'à +30 eV au-dessus de E_F : élargir la fenêtre (E max = 32).

## Questions

1. Dans la galerie, comparez les coefficients en **Γ (k = 0)**, en **k = π/2a** (milieu de Γ–X) et en **X
   (k = π/a)**. Dessinez la combinaison de 1s correspondante sur 4 mailles.
2. Pourquoi l'énergie est-elle minimale en Γ et maximale en X ? Reliez à la phase entre voisins.
3. Avec 1 électron par H, quelle fraction de la bande est occupée ? Quelle orbitale cristalline se trouve au
   niveau de Fermi ? Est-elle liante, anti-liante, non liante ?
4. Mesurez l'énergie de la bande en Γ et en X et comparez à H_ii = −13,6 eV. La bande est-elle symétrique
   autour de H_ii ? Quel terme de l'eHT en est responsable ? (Pensez au diagramme de H₂ avec recouvrement.)
5. COOP entre **1ᵉʳˢ voisins** : où est-il positif, nul, négatif ? Reliez à la question 1.
6. COOP entre **2ᵉˢ voisins** : décrivez son signe en bas, au milieu et en haut de la bande. Pourquoi est-il
   de nouveau liant en k = π/a ? Pourquoi est-il beaucoup plus faible ?
7. Comparez avec la chaîne à 2 Å : largeur de bande, position de E_F par rapport à H_ii, asymétrie.

## Pour l'enseignant : résultats attendus

- Coefficients : Γ = + + + + ; π/2a : partie réelle + 0 − 0 ; X = + − + −.
- Chaîne à 1 Å : E_F = −11,04 eV. Bande de −19,12 eV (Γ) à +18,99 eV (X), soit 38 eV de large. Elle est
  stabilisée de 5,5 eV sous H_ii mais déstabilisée de 32,6 eV au-dessus : le recouvrement S (très grand à 1 Å)
  rend l'anti-liant plus déstabilisé que le liant n'est stabilisé.
- COOP 1ᵉʳˢ voisins (σ = 0,1 eV, énergies par rapport à E_F) : +0,29 vers −8 eV, 0 à E_F, −0,72 vers +30 eV.
  Valeur intégrée jusqu'à E_F (bind) : +0,347.
- COOP 2ᵉˢ voisins : +0,06 en bas, −0,01 à E_F (minimum −0,016 vers +4 eV), +0,16 en haut. Intégré jusqu'à E_F : −0,031 (faiblement
  anti-liant). En k = π/a, les voisins à 2a ont la même phase (+ − + −), d'où une interaction liante.
- Chaîne à 2 Å : E_F = −13,55 eV, presque à H_ii ; bande de 4,33 eV seulement (−15,37 à −11,04 eV), bien moins
  asymétrique : −1,8 / +2,6 eV autour de H_ii, contre −5,5 / +32,6 eV à 1 Å.
- Résultat de l'article reproduit : COOP 2ᵉˢ voisins liant aux deux bords de la bande et anti-liant au milieu.

## Suite : la chaîne double et la distorsion de Peierls

Une chaîne à a = 1,4 Å (`H_chaine_1p4A.xyz`, exemple « Chaîne d'hydrogène » de la page), décrite ensuite avec
**deux atomes par maille** (a' = 2a = 2,8 Å), puis déformée. Le vecteur est écrit dans la ligne de commentaire du
fichier XYZ (`vectors="2.8 0 0"`).

| Fichier | Distances H–H | Exemple de la page |
|---|---|---|
| `H_chaine_1p4A.xyz` | 1,40 Å, un atome par maille (a = 1,4 Å) | « Chaîne d'hydrogène » |
| `H_chaine_double.xyz` | 1,40 / 1,40 Å, a' = 2,8 Å | « Chaîne d'hydrogène double » |
| `H_chaine_double_alternee.xyz` | 1,35 / 1,45 Å (alternance, Δ = 0,1 Å), a' = 2,8 Å | « Chaîne d'hydrogène double alternée » |

```bash
PY=$(conda run -n mp-api which python)
EHT_PYTHON=$PY ../../scripts/eht-run H_chaine_1p4A.xyz --kmesh 400 1 1 --rcut 2.9 --cohp
EHT_PYTHON=$PY ../../scripts/eht-run H_chaine_double.xyz --kmesh 400 1 1 --rcut 2.9 --cohp
EHT_PYTHON=$PY ../../scripts/eht-run H_chaine_double_alternee.xyz --kmesh 400 1 1 --rcut 2.9 --cohp
```

### Questions

8. Combien de bandes pour la chaîne double ? Comparez leurs énergies en Γ à celles de la chaîne simple en Γ et
   en X. Expliquez par le **repliement** : la zone de Brillouin est deux fois plus petite (X' = π/2a).
9. Dans la galerie, dessinez les deux orbitales cristallines en Γ et en X'. Retrouvez-y les orbitales de la
   chaîne simple à k = 0, π/a et π/2a.
10. Avec 2 électrons par maille, où est E_F ? Que se passe-t-il en X' pour la chaîne régulière ?
11. Chaîne alternée : qu'est-ce qui change en X' ? Mesurez le gap. Le système est-il encore métallique ?
12. Comparez les COOP (et −HP) des liaisons courte et longue. Quelle liaison gagne, laquelle perd ? Pourquoi la
    distorsion stabilise-t-elle la chaîne à moitié remplie (distorsion de Peierls, Hoffmann, *Solids and
    Surfaces*, chap. 4) ?

### Pour l'enseignant : résultats attendus (kmesh 400, liaisons ≤ 2,9 Å, calculés le 02/12/2026)

- Chaîne simple à 1,4 Å : bande de −17,38 eV (Γ) à −3,71 eV (X), soit 13,7 eV ; E_F = −13,08 eV. COOP
  intégrée jusqu'à E_F : 1ᵉʳˢ voisins (1,4 Å) +0,241, 2ᵉˢ voisins (2,8 Å) −0,004 ; HP 1ᵉʳˢ voisins −5,74 eV.
- Chaîne double régulière : 2 bandes ; en Γ, −17,38 et −3,71 eV, soit le bas (Γ) et le haut (X) de la chaîne
  simple. En X', les deux bandes sont dégénérées à −13,08 eV = E_F : métal, comme la chaîne simple. COOP
  H–H 1,40 Å +0,241 ; HP −5,73 eV.
- Chaîne alternée (1,35 / 1,45 Å) : en X', −13,51 et −12,61 eV, gap de **0,90 eV** au niveau de Fermi
  (E_F = −13,51 eV, haut de la bande pleine) : isolant. En Γ, −17,39 et −3,67 eV, presque inchangés.
- COOP jusqu'à E_F : liaison courte +0,331, liaison longue +0,157 (régulière : +0,241 chacune).
  HP : −7,89 et −3,73 eV (régulière : −5,73 chacune).

## Suite : réseaux d'hydrogène 2D et 3D

La même orbitale 1s, une par maille, répétée selon deux puis trois directions (a = 1,4 Å).

| Fichier | Réseau | Exemple de la page |
|---|---|---|
| `H_carre.xyz` | carré 2D, a = b = 1,4 Å (`vectors="1.4 0 0; 0 1.4 0"`) | « Réseau carré d'hydrogène (2D) » |
| `H_cubique.POSCAR` | cubique simple 3D, a = 1,4 Å | « Réseau cubique d'hydrogène (3D) » |

```bash
EHT_PYTHON=$PY ../../scripts/eht-run H_carre.xyz --kmesh 48 48 1 --rcut 2.1 --cohp
EHT_PYTHON=$PY ../../scripts/eht-run H_cubique.POSCAR --kmesh 25 25 25 --rcut 2.1 --cohp
```

### Questions

13. Réseau carré : dessinez les orbitales de Bloch en Γ (0, 0), X (0, ½) et M (½, ½). Combien de voisins
    sont en phase, en opposition de phase ? Classez les trois énergies.
14. En X = (0, ½), chaque H a deux voisins en phase (selon a) et deux en opposition de phase (selon b) : on
    attend une énergie au milieu de la bande (entre Γ et M). Comparez avec le calcul. Pourquoi X est-il un peu en
    dessous du milieu ? Pensez au recouvrement S.
15. Cube : mêmes questions en Γ, X, M et R. Comparez la largeur de bande de la chaîne (2 voisins), du carré (4)
    et du cube (6).
16. COOP des 2ᵉˢ voisins (diagonale, 1,98 Å) : liante ou anti-liante jusqu'à E_F ?

### Pour l'enseignant : résultats attendus (liaisons ≤ 2,1 Å, calculés le 02/12/2026)

- Carré 2D (kmesh 48 × 48) : Γ −20,06 eV, X −8,70 eV, M +5,18 eV ; E_F = −10,71 eV. COOP 1,40 Å +0,128 ;
  1,98 Å −0,013 ; HP 1,40 Å −3,04 eV.
- Cube 3D (kmesh 25³) : Γ −21,78 eV, X −12,98 eV, M −0,11 eV, R +13,14 eV ; E_F = −9,90 eV. COOP 1,40 Å
  +0,110 ; 1,98 Å −0,016 ; HP 1,40 Å −2,61 eV.
- Carré : milieu de la bande (Γ + M) / 2 = −7,44 eV, X un peu en dessous (−8,70 eV) : avec S ≠ 0, les
  combinaisons anti-liantes montent plus que les liantes ne descendent.
- Largeur de bande : 13,7 eV (chaîne), 25,2 eV (carré), 34,9 eV (cube) : elle croît avec le nombre de voisins,
  et le haut de la bande s'éloigne plus de H_ii (−13,6 eV) que le bas (effet du recouvrement S).

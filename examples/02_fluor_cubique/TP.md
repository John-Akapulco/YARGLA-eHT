# TP 2 : un fluor cubique simple (hypothétique)

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, SI §9. C'est le **devoir maison** de l'article,
réussi par presque tous les étudiants de 3ᵉ année. Ce solide n'existe pas : c'est l'analogue 3D de la chaîne
H, avec des orbitales s **et p**.

## Objectif

Attribuer chaque bande à une orbitale (2s, 2p_x, 2p_y, 2p_z) en raisonnant seulement sur (i) la phase des
orbitales voisines à chaque point k et (ii) le fait que le recouvrement **σ** des 2p est plus fort que le
recouvrement **π**.

## Lancer

```bash
../../scripts/eht-run -v "-smear gauss -sigma 0.3 -fatorb" F_cubique.POSCAR --kmesh 25 25 25 --pdos orbital --rcut 2.1 --cohp
```

- `--pdos orbital` : DOS projetées sur s, p_x, p_y et p_z séparément ;
- `-fatorb` : fat bands par orbitale (menu « Fat bands » : F-px, F-py, F-pz) ;
- `--rcut 2.1` : liaison F–F à 2 Å comptée pour le COOP (le critère covalent par défaut l'exclurait).

Ou, dans l'interface `eht-gui` (http://127.0.0.1:8765) : charger `F_cubique.POSCAR` ; carte 2, grille
25 × 25 × 25 ; carte 4, DOS projetées « par élément et par orbitale », cocher « fat bands par orbitale »,
liaisons d < 2,1 Å ; réglages avancés, lissage σ = 0,3 eV. L'aperçu affiche la commande `eht-run` équivalente.

Chemin de bandes : Γ (0,0,0) – X (0,½,0) – M (½,½,0) – Γ – R (½,½,½) – X | M – R.

## Questions

1. **Avant de regarder le calcul**, dessinez les orbitales cristallines 2s en Γ, X, M et R (vue selon c,
   3 × 3 mailles). Classez ces quatre points par énergie croissante de la bande s.
2. Faites de même pour 2p_y le long de Γ → X (k selon b) : en Γ, les lobes voisins le long de b sont-ils
   en phase ? L'interaction σ est-elle liante ou anti-liante ? Et en X ?
3. Même question pour 2p_x et 2p_z le long de Γ → X, en recouvrement π.
4. Prédisez quelle bande p descend et lesquelles montent de Γ à X. Vérifiez avec les fat bands F-px, F-py,
   F-pz et avec la galerie d'orbitales.
5. En M (½,½,0), quelles orbitales p sont σ liantes dans les deux directions ? Laquelle est π anti-liante ?
6. En Γ et en R, les trois bandes p sont dégénérées. Pourquoi ? (Symétrie cubique.) Dans la galerie, les
   orbitales dégénérées apparaissent mélangées : est-ce un défaut du calcul ?
7. Intégrez les PDOS jusqu'à E_F (« Données et conventions ») : combien d'électrons s, combien d'électrons p ?
   Pourquoi le système est-il métallique ?

## Pour l'enseignant : résultats attendus

Énergies par rapport à E_F (E_F = −16,51 eV) :

| Point k | bande s | bandes p |
|---|---|---|
| Γ | −28,73 (minimum) | −0,22 (p_x, p_y, p_z dégénérées) |
| X (0,½,0) | −24,92 | **p_y −3,62** (σ liante) ; p_x, p_z +0,17 (π anti-liantes) |
| M (½,½,0) | −21,32 | p_x, p_y −2,95 (σ liantes) ; **p_z +0,53** (π anti-liante) |
| R (½,½,½) | −17,91 (maximum) | −2,36 (dégénérées) |

- Bande s : liante partout en Γ (toutes les 1s en phase), anti-liante partout en R.
- Bandes p : pour un recouvrement σ, l'alternance de phase (k = π/a) est **liante** (le lobe + fait face au
  lobe +) : c'est l'inverse de la bande s. Pour le π, l'ordre est le même que pour s.
- PDOS jusqu'à E_F : s = 2,00, p_x = p_y = p_z = 1,67, soit p = 5,00 ; 7 électrons au total. Une bande p est
  partiellement occupée : métal (article : « s integration crosses at 2, p at 5 »).
- COOP F–F (2 Å) : faible, +0,013 intégré jusqu'à E_F.

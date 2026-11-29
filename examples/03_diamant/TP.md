# TP 3 : le diamant, un isolant

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, SI §4 à 6 (paramètres eHT par défaut).

## Objectif

Lire une structure de bandes et une DOS d'isolant ; vérifier que la DOS intégrée jusqu'à E_F donne le nombre
d'électrons ; relier la PDOS à l'hybridation sp³ ; lire un COOP de liaison covalente.

## Lancer

```bash
../../scripts/eht-run -v "-smear gauss -sigma 0.3" diamant.POSCAR --kmesh 20 20 20 --cohp
```

Le POSCAR est déjà la **maille primitive** (2 atomes). Avec la maille conventionnelle cubique (8 atomes), les
bandes seraient « repliées » : essayez avec `--primitive` sur un CIF conventionnel pour le constater.

## Questions

1. Le diamant est-il métallique, semi-conducteur ou isolant ? Donnez la valeur du gap et le point k où il se
   trouve.
2. Dans « Données et conventions », vérifiez la DOS intégrée jusqu'à E_F. Que vaut-elle jusqu'au haut des
   bandes de valence et de conduction ? Pourquoi ?
3. PDOS : combien d'électrons s et p par maille ? Déduisez une configuration s^x p^y par carbone. Que
   représente l'écart à s² p² ?
4. COOP C–C : où est-il positif, négatif ? Que valent les bandes de valence et de conduction du point de vue
   de la liaison ?
5. Faites varier σ (0,05 ; 0,3 ; 1 eV) : que devient la DOS dans le gap ? Pourquoi faut-il se méfier d'un σ
   trop grand ?
6. Le gap du diamant réel est **indirect** (5,5 eV). Que donne l'eHT avec les paramètres standard ?

## Pour l'enseignant : résultats attendus

- E_F = −9,3566 eV (article : −9,35545 eV, grille 20³). Gap **4,97 eV, direct en Γ** (article : « 5 eV, at
  the Γ point »). L'eHT standard ne reproduit pas le caractère indirect du gap réel.
- DOS intégrée : 8,00 électrons à E_F (2 × 4), 16 en haut des bandes (2 × 8 orbitales).
- PDOS à E_F : s 2,29, p 5,71, soit s^1,14 p^2,86 par C : la promotion s → p traduit l'hybridation sp³.
- COOP C–C (1,545 Å, 4 liaisons par C) : positif dans toute la valence, négatif dans la conduction. Valeur
  intégrée jusqu'à E_F : 0,785 par liaison (égale à la population de recouvrement de Mulliken). −HP intégré :
  +20,4 eV (liant).

# TP 4 : le sodium, un métal

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, fig. 2 ; paramètres Na ajustés sur VASP-PBE
(SI §2), fournis dans `Na_PBE.parms`.

## Objectif

Reconnaître un métal sur la structure de bandes et sur la DOS ; comprendre pourquoi une bande à moitié remplie
conduit.

## Lancer

```bash
../../scripts/eht-run -v "-smear gauss -sigma 0.3" Na_cc.POSCAR --kmesh 20 20 20 --params Na_PBE.parms --cohp
```

Dans l'interface `eht-gui` : charger `Na_cc.POSCAR`, puis `Na_PBE.parms` dans « Paramètres eHT ajustés » ;
grille 20 × 20 × 20 ; σ = 0,3 eV (réglages avancés). Pour la question 6, bouton « Retirer ».

Maille primitive du cubique centré, 1 atome, a = 4,29 Å (l'article ne donne pas la valeur utilisée).

## Questions

1. Combien d'électrons de valence par maille ? Quelle fraction de la bande 3s est occupée ?
2. Où se trouve E_F par rapport à la bande la plus basse ? Que vaut la DOS à E_F ? Comparez au diamant.
3. Pourquoi un métal conduit-il même à 0 K, alors qu'un isolant ne conduit pas ?
4. PDOS : la bande occupée est-elle purement 3s ? D'où vient la part 3p ?
5. La maille conventionnelle du cubique centré contient 2 atomes. Que deviendrait la structure de bandes si
   l'on calculait avec elle ?
6. Relancez sans `--params` (paramètres standard de Na) : qu'est-ce qui change ?

## Pour l'enseignant : résultats attendus

- E_F = −4,733 eV. 1 électron par maille : la bande de plus basse énergie est à moitié pleine.
- DOS(E_F) ≈ 0,44 état/eV/maille (σ = 0,05 eV), finie : métal.
- Bande la plus basse : 4,83 eV de large, minimum en Γ, maximum en P (selon le chemin standard).
- PDOS jusqu'à E_F : 3s 0,79, 3p 0,22 électron : hybridation s–p dans la bande de conduction. (Total 1,01 et
  non 1 : avec σ = 0,3 eV, le lissage déborde au-delà de E_F, où la DOS d'un métal n'est pas nulle.)
- COOP Na–Na (3,715 Å, 8 voisins) : +0,093 intégré, faiblement liant.
- Maille conventionnelle : deux fois plus de bandes, repliées dans une zone de Brillouin deux fois plus petite.
- Paramètres standard (ζ = 0,733 pour 3s et 3p, orbitales plus diffuses) : E_F = −4,759 eV, mais bande la plus
  basse beaucoup plus large (10,55 eV au lieu de 4,83 eV), plus de caractère 3p (s 0,67 / p 0,34) et COOP
  Na–Na de +0,163. Les orbitales trop diffuses exagèrent les recouvrements.

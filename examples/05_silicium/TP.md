# TP 5 : le silicium, un semi-conducteur à gap indirect

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, fig. 3 ; paramètres Si ajustés sur VASP-HSE06
(SI §2), fournis dans `Si_HSE06.parms` (orbitales 3s, 3p **et 3d**).

## Objectif

Distinguer gap direct et gap indirect ; voir que la qualité d'un calcul eHT dépend fortement de ses paramètres.

## Lancer

```bash
# paramètres ajustés (article)
../../scripts/eht-run -n Si -v "-smear gauss -sigma 0.3" Si.POSCAR --kmesh 20 20 20 --params Si_HSE06.parms --cohp
# paramètres standard, pour comparer
../../scripts/eht-run -n Si_std -v "-smear gauss -sigma 0.3" Si.POSCAR --kmesh 20 20 20 --cohp
```

Dans l'interface `eht-gui` : charger `Si.POSCAR`, puis `Si_HSE06.parms` dans « Paramètres eHT ajustés » ;
grille 20 × 20 × 20 ; σ = 0,3 eV. Nommer le calcul `Si`, puis le relancer sous le nom `Si_std` après
« Retirer » les paramètres.

## Questions

1. Avec les paramètres ajustés : où sont le haut de la bande de valence et le bas de la bande de conduction ?
   Le gap est-il direct ou indirect ? Que vaut-il ?
2. Comparez au silicium réel (gap indirect 1,17 eV, minimum de conduction à environ 85 % de Γ–X).
3. Avec les paramètres standard : que deviennent le gap et sa nature ? Qu'en conclure sur la transférabilité
   des paramètres eHT ?
4. PDOS : quelle est la contribution des 3s, 3p et 3d sous E_F ? Où se trouve la 3s ? Les 3d sont-elles
   occupées ?
5. Pourquoi l'ajustement a-t-il été fait sur un calcul HSE06 plutôt que PBE ?

## Pour l'enseignant : résultats attendus

| | paramètres ajustés (HSE06) | paramètres standard |
|---|---|---|
| E_F | −8,312 eV | −7,381 eV |
| gap | **1,84 eV, indirect** | 4,84 eV, **direct en Γ** |
| haut de valence | Γ | Γ |
| bas de conduction | k = (0,317 ; 0 ; 0,317), à 63 % de Γ–X | Γ |
| PDOS à E_F (s / p / d) | 2,68 / 5,31 / 0,02 | 2,27 / 5,73 / — |

- Seuls les paramètres ajustés donnent le caractère indirect du gap (article : « clearly shows the (indirect)
  band gap ») ; le gap reste surestimé (1,84 eV contre 1,17 eV).
- Les 3d ne sont presque pas occupées (0,02 électron) mais modifient fortement la bande de conduction.
- PBE sous-estime les gaps ; HSE06 est plus proche de l'expérience pour les semi-conducteurs.
- COOP Si–Si (2,352 Å) : +0,818 intégré.

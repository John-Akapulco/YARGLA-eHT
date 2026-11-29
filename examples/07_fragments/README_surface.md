# Molécules en surface : CO adsorbé sur Ni(100), c(2×2)

Module « Molécules en surface : interactions orbitalaires ». Le calcul est fait par bind (mot-clé `FCO` de
YAeHMOP) ; `poscar2bind.py --fragments` écrit la section des fragments. La méthode des fragments sur des molécules
isolées est présentée dans la [fiche des fragments moléculaires](README.md).

```bash
../../scripts/eht-run CO_Ni100.POSCAR --fragments auto --cohp --kmesh 10 10
```

Couche de deux plans de Ni (2 Ni par plan dans la maille c(2×2)), CO sur un Ni du dessus (Ni–C 1,80 Å, C–O
1,15 Å), 15 Å de vide : la périodicité 2D est détectée seule. `--fragments auto` coupe les liaisons métal–non-métal :
fragment 1 = Ni₄ (étendu), fragment 2 = CO (fini).

La page montre :
- la **DOS projetée sur les orbitales de CO isolé** (5σ, 1π, 2π*…, regroupées par dégénérescence) : le 5σ s'élargit
  et descend sous E_F, le 2π* garde une petite partie occupée ;
- le **tableau donation / rétrodonation** : occupation de chaque orbitale de CO isolé et dans le solide (moyenne sur
  la zone de Brillouin) : 5σ 2,00 → 1,43 (donation vers le métal), 2π* 0 → 0,14 (rétrodonation), le modèle de
  Blyholder. L'eHT exagère la donation (CO chargé +0,63) ; c'est la tendance qui compte ;
- le **diagramme FCO** à chaque point k de la galerie : orbitales cristallines du sous-réseau Ni₄ et du sous-réseau
  CO à ce k, et orbitales du solide au centre.

Référence : R. Hoffmann, *Solids and Surfaces: A Chemist's View of Bonding in Extended Structures*, VCH, 1988
(chapitre sur la chimisorption de CO).

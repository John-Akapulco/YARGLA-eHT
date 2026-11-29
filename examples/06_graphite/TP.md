# TP 6 : le graphite, un semi-métal

Référence : Avery *et al.*, *J. Chem. Educ.* 2018, 95, 331, fig. 4 et SI §7 ; paramètres C ajustés sur le
graphite VASP-PBE (SI §2), fournis dans `C_graphite_PBE.parms`.

## Objectif

Séparer les bandes σ (sp²) et π (p_z) d'un solide en couches ; mesurer l'hybridation avec les PDOS ;
comprendre ce qu'est un semi-métal et les artefacts du lissage.

## Lancer

```bash
../../scripts/eht-run -v "-smear gauss -sigma 0.3 -fatorb" graphite.POSCAR --kmesh 25 25 25 --params C_graphite_PBE.parms --pdos orbital --cohp
```

Dans l'interface `eht-gui` : charger `graphite.POSCAR`, puis `C_graphite_PBE.parms` dans « Paramètres eHT
ajustés » ; grille 25 × 25 × 25 ; DOS projetées « par élément et par orbitale », « fat bands par orbitale » ;
σ = 0,3 eV.

Graphite hexagonal AB (P6₃/mmc), a = 2,464 Å, c = 6,711 Å, 4 atomes par maille.

## Questions

1. Fat bands C-pz puis C-px et C-py : quelles bandes sont σ, lesquelles sont π ? Lesquelles sont les plus
   dispersées, et pourquoi ?
2. Comparez la dispersion le long de Γ–A (perpendiculaire aux feuillets) et le long de Γ–M–K (dans les
   feuillets). Que dit-elle des interactions entre feuillets ?
3. Où les bandes π se croisent-elles, et à quelle énergie par rapport à E_F ? Le graphite a-t-il un gap ?
4. Diminuez σ (0,3 → 0,05 eV) : que devient la DOS à E_F ? Pourquoi parle-t-on de semi-métal ?
5. Intégrez les PDOS jusqu'à E_F : électrons s, p_x + p_y, p_z. Comment interpréter ces valeurs en termes
   d'hybridation sp² et d'électrons π ? Calculez le rapport (p_x + p_y)/s.
6. Galerie d'orbitales, bande π la plus basse en Γ puis la bande π à E_F en K : dessinez la phase des p_z.
7. Relancez sans `--params` : comment changent les intégrales s et p ?

## Pour l'enseignant : résultats attendus

- E_F = −11,003 eV. Les deux bandes π se touchent en K et en H (et tout le long de K–H), 0,14 eV au-dessus de
  E_F : pas de gap, la plus haute bande π occupée dépasse légèrement E_F près de K et H (petites poches de trous) : semi-métal. Avec σ = 0,3 eV,
  la DOS à E_F semble finie ; avec σ = 0,05 eV, elle est presque nulle (0,11 état/eV/maille, reste du lissage).
  C'est le point souligné par l'article.
- PDOS jusqu'à E_F : s 5,00 ; p_x 3,50 + p_y 3,50 = 7,00 ; p_z 4,00. Article : 4,94 / 7,01 / 4,04. Environ
  12 électrons sp² (σ) et 4 électrons π pour 4 C. Rapport (p_x + p_y)/s = 1,40 (article : 1,42, « s-rich
  hybrids » : un sp² idéal donnerait 2).
- Paramètres standard : s 4,55 ; p_x + p_y 7,45 ; p_z 4,00.
- Bandes σ très dispersées (liaisons covalentes dans le plan) ; bandes π moins dispersées ; très faible
  dispersion selon Γ–A (interactions faibles entre feuillets).
- COOP C–C (1,423 Å) : +0,897 intégré.

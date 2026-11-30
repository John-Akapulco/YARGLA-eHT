# Méthode des orbitales de fragments : molécules

Molécules (0D) découpées en fragments : diagramme d'interaction et diagramme d'OM de la page `yargla-eht`. Le calcul est fait par bind (mots-clés `FMO`
et `FCO` de YAeHMOP) ; `poscar2bind.py --fragments` écrit la section des fragments.

## 0. Premiers cas : H₂ = H + H, HCl = H + Cl, H₃⁻ = (H···H) + H⁻

Dans le formulaire (module « Orbitales de fragments »), l'aperçu affiche un tableau des fragments avec une case de
charge par fragment : le nombre d'électrons de chaque fragment isolé suit (électrons de valence − charge), et la page
signale si la somme des charges diffère de la charge du système.

```bash
../../scripts/eht-run H2.xyz --format xyz --fragments "1;2" --cohp
../../scripts/eht-run HCl.xyz --format xyz --fragments "1;2" --cohp
../../scripts/eht-run H3m.xyz --format xyz --fragments "1,3;2" --fragment-charges "0,-1" --charge -1 --cohp
```

- **H₂** (D₂h) : deux orbitales 1s de même énergie (−13,6 eV) donnent σ (1a<sub>g</sub>, −17,6 eV, deux électrons) et
  σ* (1b<sub>1u</sub>, +4,3 eV) ; σ* est plus déstabilisée que σ n'est stabilisée (recouvrement non nul).
- **HCl** (C₂ᵥ, z selon la liaison) : la 1s de H (−13,6 eV) interagit avec la 3p<sub>z</sub> (et un peu la 3s) de Cl ;
  les 3p<sub>x</sub>, 3p<sub>y</sub> de Cl restent non liantes (paire π 1b₁/1b₂ à −14,2 eV, l'énergie de la 3p de Cl).
  Les occupations des OF montrent la polarisation : H 1s 1 → 0,74, Cl 3p<sub>z</sub> 1,67 → 1,45… charges des fragments
  H +0,26, Cl −0,26.
- **H₃⁻** linéaire symétrique (liaison à trois centres et quatre électrons) : fragment H···H (atomes 1 et 3, charge 0)
  et H⁻ central (atome 2, charge −1). Les OF de H···H sont σ<sub>g</sub> (1a<sub>g</sub>) et σ<sub>u</sub> (1b<sub>1u</sub>) ; seule
  σ<sub>g</sub> a la symétrie de la 1s centrale. OM : liante 1a<sub>g</sub> (−17,6 eV), **non liante** 1b<sub>1u</sub> (−12,7 eV,
  portée par les seuls atomes terminaux, l'OF σ<sub>u</sub> inchangée) et antiliante 2a<sub>g</sub>. Occupations : σ<sub>g</sub>
  2 → 1,07, σ<sub>u</sub> 0 → 2, H⁻ 1s 2 → 0,93 ; charges : H···H −1,07, H central +0,07 : la charge négative se
  place sur les atomes terminaux, comme le prévoit le modèle à trois centres et quatre électrons (Rundle–Pimentel).

## 0 bis. AH₃ = A + H₃ : NH₃ et BH₃

Le triangle H₃ (équilatéral, D₃ₕ, celui du diagramme de Walsh de H₃⁺ à 60°) sert de fragment : ses OF sont a₁′
(liante, les trois 1s en phase) et la paire dégénérée e′. L'atome central apporte s, p<sub>x</sub>, p<sub>y</sub> et
p<sub>z</sub>.

```bash
../../scripts/eht-run NH3.xyz --format xyz --fragments "1;2,3,4" --fragment-charges "0,0" --cohp
../../scripts/eht-run BH3.xyz --format xyz --fragments "1;2,3,4" --fragment-charges "0,0" --cohp
```

- **BH₃ plan** (D₃ₕ, B–H 1,19 Å, 6 électrons) : la 2s de B (−15,2 eV) et l'OF a₁′ de H₃ (−15,19 eV) ont presque la même
  énergie et se mélangent à parts égales (OM 1a₁′, −19,6 eV) ; les 2p<sub>x</sub>, 2p<sub>y</sub> de B et l'OF e′ donnent
  la paire liante 1e′ (−14,65 eV, 65 % sur H₃). La 2p<sub>z</sub> de B (a₂″) ne trouve **aucun partenaire** dans le triangle
  plan : elle reste la BV non liante à −8,5 eV, exactement l'énergie de la 2p de B. C'est l'orbitale vacante de l'acide
  de Lewis BH₃. Charges des fragments : B +0,62, H₃ −0,62.
- **NH₃ pyramidal** (C₃ᵥ, N–H 1,012 Å, H–N–H 106,7°, 8 électrons) : 1a₁ (−28,6 eV, 2s de N à 71 %), paire 1e (−16,46 eV),
  puis la HO **2a₁** à −13,72 eV, sous la 2p de N (−13,4 eV) : la 2p<sub>z</sub> est occupée à 1,91 et se stabilise un peu
  par la pyramidalisation, qui lui permet de recouvrir l'OF a₁ de H₃. C'est la paire libre de la base de Lewis NH₃.
  Charges : N −0,70, H₃ +0,70.
- **Lien avec le diagramme de Walsh** (module « Diagrammes de Walsh », exemples NH₃ et BH₃) : la 1a₂″ de la molécule
  plane devient 2a₁ en pyramide. Elle est vide pour BH₃ (6 électrons), qui reste plan, et occupée pour NH₃
  (8 électrons), qui se pyramidalise. L'énergie de cette HO baisse avec l'angle de pyramidalisation.

## 0 ter. Ni₈C₆ octaédrique = Ni₈ + C₆ (exemple OCTA.IN du manuel de CACAO)

```bash
../../scripts/eht-run Ni8C6.xyz --format xyz --fragments "1,2,3,4,5,6,7,8;9,10,11,12,13,14" --fragment-charges "0,0" --cohp
```

Cube Ni₈ (chaque Ni à 1,70 Å du centre, sur un axe C₃ : Ni–Ni 1,96 Å), six C sur les axes C₄ à 2,30 Å (Ni–C 1,91 Å),
104 électrons de valence. Le groupe est Oₕ. Les étiquettes de la page sont celles de son sous-groupe D₂ₕ, avec les axes
C₄ sur x, y et z (le manuel de CACAO demande déjà un axe C₄ sur z pour une bonne attribution). Un triplet
« b<sub>1u</sub>/b<sub>2u</sub>/b<sub>3u</sub> » est donc un niveau t<sub>1u</sub> ou t<sub>2u</sub> de Oₕ, un triplet
« b<sub>1g</sub>/b<sub>2g</sub>/b<sub>3g</sub> » un t<sub>1g</sub> ou t<sub>2g</sub>.

- La HO est le triplet 7b<sub>1u</sub>/7b<sub>2u</sub>/7b<sub>3u</sub> à −12,16 eV : il porte 4 électrons pour 6 places (1,33
  chacune). En Hückel étendu, cette couche ouverte vient du remplissage par énergie ; la BV est le triplet suivant,
  8b<sub>u</sub>, à −11,35 eV.
- Charges des fragments : Ni₈ −1,14, C₆ +1,14.

## 0 quater. Champ des ligands et groupes non abéliens : benzène, [PtH₄]²⁻, [FeH₆]⁴⁻, [NiH₄]⁴⁻, CO₃²⁻, [CoH₅]⁴⁻

Les ligands H⁻ ne donnent que des interactions σ : le schéma du champ des ligands apparaît sans les complications des
liaisons π. Les étiquettes sont celles du groupe complet de la molécule (D₆ₕ, D₄ₕ, Oₕ, T_d, D₃ₕ, C₄ᵥ). Les orbitales
de chaque fragment sont aussi étiquetées dans ce groupe : la 5d de Pt²⁺ isolé devient « a₁g/b₁g/b₂g/e_g », ce qui
montre d'un coup comment elle se scinde dans le complexe.

```bash
../../scripts/eht-run C6H6.xyz --format xyz --cohp
../../scripts/eht-run PtH4.xyz --format xyz --charge -2 --cohp
../../scripts/eht-run PtH4.xyz --format xyz --charge -2 --fragments "1;2,3,4,5" --fragment-charges "2,-4" --cohp
../../scripts/eht-run FeH6.xyz --format xyz --charge -4 --cohp
../../scripts/eht-run FeH6.xyz --format xyz --charge -4 --fragments "1;2,3,4,5,6,7" --fragment-charges "2,-6" --cohp
../../scripts/eht-run NiH4.xyz --format xyz --charge -4 --cohp
../../scripts/eht-run NiH4.xyz --format xyz --charge -4 --fragments "1;2,3,4,5" --fragment-charges "0,-4" --cohp
../../scripts/eht-run CO3.xyz --format xyz --charge -2 --fragments "1;2,3,4" --fragment-charges "4,-6" --cohp
../../scripts/eht-run CoH5.xyz --format xyz --charge -4 --fragments "1;2,3,4,5,6" --fragment-charges "1,-5" --cohp
```

| Système | Groupe | Électrons | Résultat (bind, paramètres par défaut) |
|---|---|---|---|
| benzène (C–C 1,397 Å) | D₆ₕ | 30 | π : 1a₂ᵤ (−14,52 eV), 1e₁g HO (−12,80), 1e₂ᵤ BV (−8,32), 1b₂g (−4,74) |
| [PtH₄]²⁻ (Pt–H 1,60 Å) | D₄ₕ | 16 (d⁸) | HO 2a₁g (d_{z²}, −12,28) ; d_{xy}, d_{xz}, d_{yz} 1b₂g/1e_g (−12,59) ; BV 2b₁g = d_{x²−y²}–H σ* (−6,43) |
| [FeH₆]⁴⁻ (Fe–H 1,60 Å) | Oₕ | 18 (d⁶) | HO 1t₂g (−12,60, d non liantes) ; BV 2e_g σ* (−7,36) : Δ_o ≈ 5,2 eV |
| [NiH₄]⁴⁻ (Ni–H 1,55 Å) | T_d | 18 (d¹⁰) | 1e (−14,20) sous 2t₂ (HO, −12,52) : l'ordre est inversé par rapport à l'octaèdre |
| CO₃²⁻ (C–O 1,29 Å) | D₃ₕ | 24 | HO 1a₂′ (−14,42, paires libres des O) ; BV 2a₂″ π* (−8,01) |
| [CoH₅]⁴⁻ (Co–H 1,55 Å) | C₄ᵥ | 18 (d⁸) | 1b₂/2e (−13,18) ; HO 3a₁ (d_{z²}, −10,77) ; BV 2b₁ (d_{x²−y²}, −7,75) |

- **Fragments.** Les OF du ligand ont les symétries des orbitales du métal avec lesquelles elles interagissent : a₁g,
  t₁ᵤ et e_g pour H₆ ; a₁g, eᵤ et b₁g pour le carré H₄ ; a₁ et t₂ pour le tétraèdre H₄. Les d du métal qui n'ont pas
  de partenaire (t₂g dans Oₕ, b₂g et e_g dans D₄ₕ, e dans T_d) restent non liantes.
- **Conventions.** Dans D₄ₕ, l'axe C₂′ passe par les ligands, donc d_{x²−y²} est b₁g et d_{xy} b₂g. Dans C₄ᵥ, le
  plan σv contient les ligands de la base.
- **Charges des fragments.** Les charges formelles données (Pt²⁺, (H₄)⁴⁻…) fixent le nombre d'électrons de chaque
  fragment isolé. Les charges obtenues après interaction sont dans le tableau des fragments : Pt −0,41 et H₄ −1,59
  pour [PtH₄]²⁻.

## 1. Molécule : l'éthylène construit à partir de deux CH₂

```bash
cd examples/07_fragments
../../scripts/eht-run ethylene.xyz --fragments "1,3,4;2,5,6" --cohp
```

Le fichier xyz n'a pas de maille : le calcul est moléculaire (0D). Les atomes 1, 3, 4 (C et ses deux H) forment le
fragment 1, les atomes 2, 5, 6 le fragment 2. La page montre le **diagramme d'interaction** : orbitales des deux
CH₂ isolés à gauche et à droite, orbitales de l'éthylène au centre, traits selon la contribution de chaque orbitale
de fragment (OF) à chaque orbitale moléculaire (OM).

À observer :
- la π de l'éthylène (OM la plus haute occupée) est faite pour moitié de l'OF n°4 de chaque CH₂ (la p
  perpendiculaire au plan) ; la π* (OM vacante la plus basse) en est la combinaison antiliante ;
- le tableau des occupations : chaque CH₂ isolé est compté avec 6 électrons, sa paire libre σ (n°3) doublement
  occupée et sa p (n°4) vide (carbène singulet) ; dans l'éthylène, n°3 → 1,19 et n°4 → 1,00 : la liaison σ C–C
  et la liaison π mettent les deux fragments en commun ;
- un clic sur une OM du diagramme la dessine dans la galerie d'orbitales.

Le cas d'une molécule adsorbée sur une surface (CO sur Ni(100)) est traité dans le module « Molécules en surface » :
[fiche CO sur Ni(100)](README_surface.md).

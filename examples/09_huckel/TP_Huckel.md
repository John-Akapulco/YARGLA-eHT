# TP Hückel : systèmes π et réactivité

D'après le TP 1 « Méthode de Hückel simple et applications » du polycopié de travaux pratiques de chimie théorique de
L3 PC (C. Bachmann, G. Frapper). Les calculs se font dans la page [Hückel π](/huckel), sans connexion. Le menu
**« TP Hückel… »** contient toutes les molécules du TP, numérotées comme dans le polycopié, et la méthode passe
d'elle-même en **Hückel simple** (énergies E = α + xβ, en unités de β ; β < 0, donc x > 0 est liant).

Paramètres des hétéroatomes (Streitwieser, tableau du polycopié), modifiables en bas de la page :

| atome | e⁻ π | h | liaison | K | | atome | e⁻ π | h | liaison | K |
|---|---|---|---|---|---|---|---|---|---|---|
| C | 1 | 0,0 | >C=C< | 1,0 | | O (éther, furanne) `O:` | 2 | 2,0 | –O–C= | 0,8 |
| N (pyridine, imine) `N` | 1 | 0,5 | –N=C– | 1,0 | | S (thiocarbonyle) `S` | 1 | 0,4 | S=C< | 1,0 |
| N (pyrrole, amine) `N:` | 2 | 1,5 | –N–C= | 0,8 | | S (thiophène) `S:` | 2 | 1,3 | –S–C= | 0,6 |
| O (carbonyle) `O` | 1 | 1,0 | O=C< | 1,0 | | F | 2 | 3,0 | F–C= | 0,7 |
| O⁻ (énolate) `O⁻` | 2 | 0,75 | ⁻O–C= | 0,8 | | Cl | 2 | 2,0 | Cl–C= | 0,4 |

Ce que la page calcule : niveaux et électrons (HO, BV), OM dessinées (en 3D, que l'on fait tourner), coefficients,
E<sub>π</sub>, charges π q<sub>i</sub> = n<sub>π</sub>(i) − d<sub>i</sub>, indices de liaison p<sub>ij</sub>, énergie de
résonance de Hückel E<sub>R</sub> (monocycle comparé à la chaîne ouverte), moment dipolaire π, densités des orbitales
frontières, valence libre, indices de superdélocalisabilité de Fukui S<sup>élec</sup> et S<sup>nuc</sup>, électrocyclisation
(Woodward–Hoffmann) et orbitales frontières de deux molécules (cycloaddition).

Organisation conseillée : une prise en main commune (20 min), puis deux sujets sur les quatre par binôme (1 h chacun),
et un exercice complémentaire au choix. Les liens ci-dessous ouvrent directement la molécule et l'onglet utile.

## 0. Prise en main (20 min)

**Objectif** : savoir construire un système π, lire un diagramme d'OM et contrôler un résultat.

1. Ouvrir [l'éthylène](/huckel?tp=eth). Vérifier x = ±1 (E = α ± β), les coefficients 1/√2 et E<sub>π</sub> = 2α + 2β.
2. Ouvrir [le benzène](/huckel?tp=c6h6). Vérifier les niveaux α + 2β, α + β (×2), α − β (×2), α − 2β et les indices de
   liaison 0,667. Faire tourner l'OM sélectionnée (glisser sur le dessin ; boutons « vue de dessus », « profil ») :
   les deux lobes de chaque p<sub>π</sub> sont de signes opposés de part et d'autre du plan.
3. Construire soi-même le naphtalène : outil « Cycle 6 », clic dans le vide, puis clic sur une liaison. Comparer à
   l'entrée « naphtalène » du menu (même E<sub>π</sub> = 10α + 13,683β).

**Vigilance** : le dessin ne fixe que la connectivité en Hückel simple ; la géométrie ne compte qu'en « eHT π ».

## Sujet 1. Conjugaison, aromaticité et structures

**Objectifs** : construire et lire des diagrammes d'OM π ; énergie de délocalisation ; règle de Hückel (4n + 2) ;
relier charges et moment dipolaire.

**Déroulé**

1. *Énergie de délocalisation* (25 min). Ouvrir [éthylène](/huckel?tp=eth), [méthanal](/huckel?tp=methanal),
   [butadiène](/huckel?tp=butadiene), [acroléine](/huckel?tp=acroleine). Pour chacune : diagramme, forme des OM
   (lobes, nœuds, caractère liant), occupation, E<sub>π</sub>. Calculer E<sub>D</sub> = E<sub>π</sub> − E<sub>loc</sub>
   (butadiène : 2 éthylènes ; acroléine : éthylène + méthanal). Onglet [indices de liaison](/huckel?tp=acroleine&tab=charge).
   Puis [hexatriène](/huckel?tp=hexatriene) et [octatétraène](/huckel?tp=octatetraene) : E<sub>D</sub> par double liaison ?
2. *Aromaticité* (25 min). Polyènes cycliques C<sub>n</sub>H<sub>n</sub> ([C₃H₃](/huckel?tp=c3h3), [C₄H₄](/huckel?tp=c4h4),
   [C₅H₅](/huckel?tp=c5h5), [C₆H₆](/huckel?tp=c6h6)) et linéaires C<sub>n</sub>H<sub>n+2</sub> ([C₃H₅](/huckel?tp=c3h5) …
   [C₆H₈](/huckel?tp=c6h8)) : diagrammes côte à côte, E<sub>π</sub>. La page affiche E<sub>R</sub> = E<sub>π</sub>(cycle) −
   E<sub>π</sub>(chaîne ouverte) pour un monocycle. Classer, puis traiter les ions C₃H₃±, C₅H₅±, C₇H₇±, le
   [furanne](/huckel?tp=furanne) et le [pyrrole](/huckel?tp=pyrrole). Tracer le cercle de Frost pour comprendre la
   forme des diagrammes cycliques.
3. *Moment dipolaire* (10 min). [Calicène](/huckel?tp=calicene&tab=charge) : charges, flèche du moment dipolaire π.
   Interpréter par la règle de Hückel (cation cyclopropénylium 2π + anion cyclopentadiényle 6π).

**Points de vigilance** : β < 0 (une énergie en « +xβ » avec x > 0 est stabilisante) ; dans un niveau dégénéré à
moitié rempli, les électrons sont partagés (occupations fractionnaires affichées) ; E<sub>R</sub> > 0 en unités de β
signifie E<sub>R</sub> < 0 en énergie, donc aromatique.

**Éléments de corrigé** (Hückel simple)

| molécule | E<sub>π</sub> | E<sub>D</sub> |
|---|---|---|
| éthylène | 2α + 2β | — |
| méthanal | 2α + 3,236β | — |
| butadiène | 4α + 4,472β | 0,472β |
| acroléine | 4α + 5,759β | 0,523β |
| hexatriène | 6α + 6,988β | 0,988β |
| octatétraène | 8α + 9,518β | 1,518β |

Indices de liaison : butadiène 0,894 / 0,447 / 0,894 (la liaison centrale a un caractère π partiel) ; acroléine
C1=C2 0,862, C2–C3 0,495, C3=O4 0,758 ; charges de l'acroléine : O4 −0,53, C3 +0,33, C1 +0,23 (le C terminal est
électrophile, addition 1,4). E<sub>D</sub> croît presque linéairement : environ 0,5β par double liaison ajoutée.

| espèce | e⁻ π | x des OM | E<sub>π</sub> (en β, hors nα) | E<sub>R</sub> | conclusion |
|---|---|---|---|---|---|
| C₃H₃ (radical) | 3 | 2, −1, −1 | 3,000 | +0,172β | faiblement stabilisé |
| C₃H₃⁺ | 2 | | 4,000 | +1,172β | aromatique (2 = 4n + 2, n = 0) |
| C₃H₃⁻ | 4 | | 2,000 | −0,828β | antiaromatique |
| C₄H₄ | 4 | 2, 0, 0, −2 | 4,000 | −0,472β | antiaromatique (biradical) |
| C₅H₅ (radical) | 5 | 2, 0,618 ×2, −1,618 ×2 | 5,854 | +0,390β | — |
| C₅H₅⁻ | 6 | | 6,472 | +1,008β | aromatique |
| C₅H₅⁺ | 4 | | 5,236 | −0,228β | antiaromatique |
| C₆H₆ | 6 | 2, 1 ×2, −1 ×2, −2 | 8,000 | +1,012β | aromatique |
| C₇H₇⁺ | 6 | 2, 1,247 ×2, −0,445 ×2, −1,802 ×2 | 8,988 | +0,933β | aromatique |
| C₇H₇⁻ | 8 | | 8,098 | +0,043β | ≈ non aromatique (8π) |
| furanne | 6 | | 9,131 | +0,695β | aromatique |
| pyrrole | 6 | | 8,253 | +0,735β | aromatique |

Les systèmes aromatiques ont toutes leurs OM liantes remplies et aucune OM non liante ou antiliante occupée : couche
fermée, conforme à la règle des 4n + 2 électrons π. Calicène : cycle à 5 chargé négativement (q ≈ −0,16 à −0,18 par
atome), cycle à 3 positivement (≈ +0,26 à +0,28) ; moment dipolaire π du cycle à 5 vers le cycle à 3 (pôle − vers
pôle +). Hückel surestime la valeur (13,5 D pour les seules charges π, contre 6,3 D mesurés pour le dérivé
hexaphénylé), mais l'existence et l'orientation se prévoient par la règle de Hückel.

## Sujet 2. Réactivité chimique

**Objectifs** : effet d'un substituant sur les niveaux de l'éthylène ; contrôle de charge et contrôle orbitalaire ;
critiquer un modèle.

**Déroulé**

1. *Chloroéthène* (25 min). [Chloroéthène](/huckel?tp=chloroethene) (C1 porte Cl3) : formes mésomères, puis comparer
   le diagramme à celui de l'[éthylène](/huckel?tp=eth). Quelles OM sont concernées ? Effet sur la HO (donneur π) ?
   Charges ([onglet charges](/huckel?tp=chloroethene&tab=charge)) et coefficients de la HO
   ([orbitales frontières](/huckel?tp=chloroethene&tab=front)). Mécanisme d'addition de HCl et prévision du
   1,1-dichloroéthane.
2. *Fulvène* (15 min). [Fulvène](/huckel?tp=fulvene&tab=charge) : charge de C6, sites d'attaque nucléophile et
   électrophile sous contrôle de charge.
3. *Éthénolate* (20 min). [Éthénolate](/huckel?tp=ethenolate&tab=front) (O3 de type O⁻) : charges, puis HO. Contrôle de
   charge contre contrôle orbitalaire. Prolongement : remplacer O⁻ par un O de type carbonyle (outil « Élément ») et
   mettre la charge du système à −1, puis comparer.

**Éléments de corrigé**

- Chloroéthène : niveaux x = 2,099 (OM surtout portée par Cl), 0,928 (HO, issue de la π de l'éthylène, remontée par
  la paire libre de Cl : effet **donneur π**, mésomère), −1,027. Charges π : C1 +0,017, C2 −0,035, Cl +0,018 ; HO :
  c(C2) = 0,71 > c(C1) = 0,66. H⁺ se fixe sur C2 (charge la plus négative, plus gros coefficient de la HO) ; le
  carbocation sur C1 est stabilisé par la paire libre du chlore ; Cl⁻ s'y fixe : 1,1-dichloroéthane, prévu. L'effet
  inducteur attracteur σ du chlore n'est pas décrit par un calcul π : le Cl positif traduit seulement sa donation π.
- Fulvène : q(C6) = +0,378, les carbones du cycle sont négatifs (C2 et C5 : −0,092). Contrôle de charge : un
  nucléophile attaque C6 ; un électrophile attaque C2 ou C5. Le cycle tend vers un anion cyclopentadiényle
  (6π, aromatique), d'où un moment dipolaire : pôle − sur le cycle, pôle + sur C6 (≈ 4,8 D, charges π seules).
- Éthénolate (paramètres du polycopié) : charges π q(C1) = −0,240, q(C2) = +0,058, q(O3) = +0,182. La charge totale de
  O3 vaut −1 + 0,182 = −0,82 : sous **contrôle de charge**, l'attaque se fait sur l'oxygène (électrophiles durs :
  O-alkylation, O-silylation). HO : |c(C1)| = 0,669, |c(O3)| = 0,688, presque égaux : avec ces paramètres, le contrôle
  orbitalaire ne tranche pas. Avec O (h = 1, K = 1) et la charge −1 : |c(C1)| = 0,737 > |c(O3)| = 0,591, et le
  **contrôle orbitalaire** prévoit l'attaque sur le carbone (électrophiles mous : C-alkylation). Un bon sujet de
  discussion sur la sensibilité aux paramètres.

## Sujet 3. Substitution nucléophile sur les dérivés de l'imidazole

**Objectifs** : critère de charge pour une attaque nucléophile ; indice de superdélocalisabilité de Fukui
S<sub>i</sub><sup>nuc</sup> = 2 Σ<sub>vacantes</sub> c<sub>ij</sub>²/|ε<sub>j</sub>| ; corrélation structure–réactivité.

**Déroulé**

1. Critère simple : le nucléophile (chargé −) attaque l'atome le plus positif.
2. [1-Méthylimidazole](/huckel?tp=imidazole&tab=fukui) (N1 de type pyrrole, méthyle négligé ; N3 de type pyridine) :
   relever S<sup>nuc</sup> de chaque atome et les charges. Site préféré ?
3. Dérivés de l'amination en position 2 : [phénanthro-imidazole, 9,10-d](/huckel?tp=phenanthroimidazole&tab=fukui),
   [naphto-imidazole 1,2-d (angulaire)](/huckel?tp=naphtho12&tab=fukui), [naphto-imidazole 2,3-d (linéaire)](/huckel?tp=naphtho23&tab=fukui).
   Relever S₂<sup>nuc</sup>, le mettre en regard des réactivités observées et proposer un seuil.
4. Prévoir la réactivité du [1-méthylbenzimidazole](/huckel?tp=benzimidazole&tab=fukui).

**Éléments de corrigé**

| composé | S₂<sup>nuc</sup> | q(C2) | réactivité (NH₂⁻) |
|---|---|---|---|
| 1-méthylimidazole | 1,070 | +0,094 | peu réactif |
| phénanthro[9,10-d]imidazole | 1,194 | +0,137 | peu réactif |
| naphto[1,2-d]imidazole | 1,212 | +0,151 | réactif |
| naphto[2,3-d]imidazole | 1,364 | +0,186 | réactif |
| 1-méthylbenzimidazole | 1,266 | +0,169 | prévu réactif |

Dans tous les cas, C2 a le plus grand S<sup>nuc</sup> (entre les deux azotes). Les charges désignent N1 (+0,30), qui
n'est pas substituable : l'indice de Fukui est le bon critère. Seuil de réactivité vers S₂<sup>nuc</sup> ≈ 1,20 : le
benzimidazole (1,266) est prévu réactif.

## Sujet 4. Substitution électrophile sur les aromatiques

**Objectifs** : critère de charge pour une attaque électrophile ; S<sub>i</sub><sup>élec</sup> = 2 Σ<sub>occupées</sub>
c<sub>ij</sub>²/|ε<sub>j</sub>| ; prévoir un site de nitration.

**Déroulé**

1. [Naphtalène](/huckel?tp=naphtalene&tab=fukui), [anthracène](/huckel?tp=anthracene&tab=fukui),
   [pyrrole](/huckel?tp=pyrrole4&tab=fukui), [indole](/huckel?tp=indole&tab=fukui) : S<sup>élec</sup> de chaque atome,
   comparaison avec les sites de nitration observés (flèches du polycopié). Les charges suffisent-elles ?
2. Prévoir : [benzofuranne](/huckel?tp=benzofuranne&tab=fukui), [indolizine](/huckel?tp=indolizine&tab=fukui).

**Éléments de corrigé** (plus grand S<sup>élec</sup> parmi les carbones)

| composé | site prévu (S<sup>élec</sup>) | suivant | observé |
|---|---|---|---|
| naphtalène | C1 = C4 = C5 = C8 (α) : 0,994 | C2 (β) : 0,873 | α |
| anthracène | C9 = C10 (méso) : 1,313 | C1 : 1,073 | 9 |
| pyrrole | C2 = C5 (α) : 1,315 | C3 : 1,077 | 2 |
| indole | C3 : 1,240 | C2 : 1,141 | 3 |
| benzofuranne | C2 : 1,161 | C3 : 1,159 | prévision : C2, de justesse |
| indolizine | C3 : 2,039 | C1 : 1,895 | prévision : C3, puis C1 |

Les charges π des hydrocarbures alternants (naphtalène, anthracène) sont toutes nulles : le contrôle de charge ne
distingue aucun site, l'indice de Fukui si.

## Exercices complémentaires

### A. Électrocyclisations et règles de Woodward–Hoffmann (30 min)

[Butadiène](/huckel?tp=wh_butadiene&tab=wh), [hexatriène](/huckel?tp=wh_hexatriene&tab=wh),
[octatétraène](/huckel?tp=wh_octatetraene&tab=wh), [cation allyle](/huckel?tp=wh_allylp&tab=wh),
[anion allyle](/huckel?tp=wh_allylm&tab=wh), [cation pentadiényle](/huckel?tp=wh_nazarov&tab=wh) (Nazarov).
Le panneau 4 de la page (« Propositions d'applications, exercices complémentaires », partie Woodward–Hoffmann) donne les coefficients des extrémités dans la HO (voie thermique) et la BV (voie
photochimique). Faire tourner la HO en 3D (vue de profil) pour voir quel sens de rotation des extrémités met en phase
les lobes qui se recouvrent.

Corrigé : même signe aux deux extrémités → disrotatoire ; signes opposés → conrotatoire. Butadiène (4π) : thermique
conrotatoire, photochimique disrotatoire ; hexatriène (6π) : thermique disrotatoire ; octatétraène (8π) : thermique
conrotatoire ; cation allyle (2π) : disrotatoire ; anion allyle et cation pentadiényle (4π) : conrotatoire. Règle :
4n électrons, conrotatoire thermique ; 4n + 2, disrotatoire thermique ; l'inverse en photochimie.

### B. Cycloadditions : orbitales frontières (30 min)

[Diels–Alder butadiène + éthylène](/huckel?tp=da&tab=wh), [cycloaddition 2+2 : éthylène + éthylène](/huckel?tp=cyc22&tab=wh),
[1-méthoxybutadiène + acroléine](/huckel?tp=da_regio&tab=wh). Avec deux molécules séparées, la page calcule les OM de
chacune, les écarts HO–BV, la compatibilité de phase des extrémités (approche supra-supra) et le couple d'atomes de
plus gros coefficients.

Corrigé : [4+2] — HO du butadiène (x = 0,618, extrémités −0,60 / +0,60) et BV de l'éthylène (x = −1, extrémités
+0,71 / −0,71) : phases compatibles, réaction thermique permise (écart 1,618|β|). [2+2] — HO de l'éthylène (+0,71 /
+0,71) et BV de l'autre éthylène (+0,71 / −0,71) : phases incompatibles, interdite par voie thermique, permise par
voie photochimique. Régiosélectivité : la HO du méthoxybutadiène est la plus développée sur C5 (le C4 du diène, à
l'opposé de OMe ; c = 0,60), la BV de l'acroléine sur C6 (CH₂ terminal ; c = −0,66) : la liaison C5–C6 se forme
d'abord, d'où le produit « ortho » (1,2).

### C. Hydrocarbures alternants, radical benzyle (20 min)

[Radical benzyle](/huckel?tp=benzyl) : OM non liante (x = 0), coefficients nuls sur un atome sur deux, 2/√7 = 0,756
sur CH₂ et ±1/√7 = 0,378 sur les positions ortho et para (règle des atomes étoilés de Longuet-Higgins). Pour un
alternant, les niveaux sont appariés (±x) et les charges π du neutre nulles (théorème de Coulson–Rushbrooke) :
vérifier sur le naphtalène.

### D. Azulène et naphtalène, deux isomères C₁₀H₈ (15 min)

[Azulène](/huckel?tp=azulene&tab=charge) : non alternant, cycle à 5 négatif (≈ C₅H₅⁻) et cycle à 7 positif (≈ C₇H₇⁺) :
moment dipolaire (0,8 D mesurés ; Hückel π surestime), petit écart HO–BV (azulène bleu, naphtalène incolore).

### E. Cyclooctatétraène plan et son dianion (10 min)

[COT plan](/huckel?tp=cot) (8π : deux OM non liantes à moitié remplies, biradical, antiaromatique, d'où la forme
réelle en baignoire) et [COT²⁻](/huckel?tp=cot2m) (10π : couche fermée, aromatique et plan). Relier au cercle de Frost.

### F. Couleur des polyènes, limites du modèle (20 min)

Écart HO–BV (en |β|) de l'éthylène (2,000), du butadiène (1,236), de l'hexatriène (0,890), de l'octatétraène (0,694),
du [décapentaène](/huckel?tp=decapentaene) (0,570). Avec les λ<sub>max</sub> expérimentaux (butadiène ≈ 217 nm, les
autres dans une table), calculer β « spectroscopique » = hc/(λ<sub>max</sub> × écart) pour chaque polyène : il n'est pas
constant. Hückel simple suppose des liaisons égales et tend vers un écart nul pour un polyène infini ; l'alternance
réelle des liaisons (C=C courtes, C–C longues) garde un écart fini. Pour le voir, passer en « eHT π », qui dépend de
la géométrie, et raccourcir une liaison sur deux avec l'outil « Déplacer » : l'écart HO–BV augmente. Lien avec la
partie « couleur » du TP de L1.

### G. Hückel simple et eHT π (15 min)

Refaire le benzène, le pyrrole et l'acroléine avec la méthode « eHT π » (recouvrements calculés, énergies en eV).
Mêmes formes d'OM et mêmes tendances ; la non-orthogonalité (S ≠ 0) rend les niveaux antiliants plus déstabilisés que
les liants ne sont stabilisés : le diagramme n'est plus symétrique autour de α.

## Fichiers

- `molecules.json` : les 51 molécules de la bibliothèque (coordonnées en Å, type de chaque centre π, liaisons
  numérotées à partir de 1, charge du système).
- `resultats.json` : résultats Hückel simple de chaque molécule (niveaux, occupations, coefficients, charges, indices,
  S<sup>élec</sup>, S<sup>nuc</sup>, E<sub>R</sub>, moment dipolaire, Woodward–Hoffmann, orbitales frontières), écrits par
  `tests/check_huckel.js`, qui vérifie aussi les valeurs de ce corrigé.

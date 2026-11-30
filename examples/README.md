# Exemples pédagogiques : des solides aux molécules et aux systèmes π

Ces exemples reprennent ceux de **P. Avery, H. Ludowieg, J. Autschbach et E. Zurek, « Extended Hückel
Calculations on Solids Using the Avogadro Molecular Editor and Visualizer », *J. Chem. Educ.* 2018, 95,
331–337** (DOI [10.1021/acs.jchemed.7b00698](https://doi.org/10.1021/acs.jchemed.7b00698)) et de leurs
informations supplémentaires. Ces auteurs utilisaient le même programme `bind` (YAeHMOP). Les valeurs qu'ils
publient servent donc de **référence** : chaque fiche les compare à ce que donnent nos outils.

| Dossier | Système | Ce qu'on apprend | Durée indicative |
|---|---|---|---|
| [`01_chaine_H`](01_chaine_H/TP.md) | chaîne d'hydrogène 1D, a = 1 Å (et 2 Å) | orbitale de Bloch, k = 0, π/2a, π/a ; COOP entre 1ᵉʳˢ et 2ᵉˢ voisins ; rôle du recouvrement S | 1 h |
| [`02_fluor_cubique`](02_fluor_cubique/TP.md) | F cubique simple hypothétique, a = 2 Å | bandes s et p en 3D ; recouvrements σ et π ; attribuer les bandes p_x, p_y, p_z (le devoir de l'article) | 1 h 30 |
| [`03_diamant`](03_diamant/TP.md) | diamant | isolant ; maille primitive ; DOS intégrée = électrons ; hybridation sp³ | 45 min |
| [`04_sodium`](04_sodium/TP.md) | Na cubique centré | métal : bande à moitié remplie, DOS finie à E_F | 30 min |
| [`05_silicium`](05_silicium/TP.md) | Si | semi-conducteur à gap indirect ; poids des paramètres eHT | 45 min |
| [`06_graphite`](06_graphite/TP.md) | graphite AB | semi-métal ; bandes σ (sp²) et π (p_z) ; PDOS par orbitale | 1 h |
| [`07_fragments`](07_fragments/README.md) | H₂, HCl, H₃⁻, NH₃ = N + H₃, BH₃ = B + H₃, Ni₈C₆ octaédrique, benzène, [PtH₄]²⁻, [FeH₆]⁴⁻, [NiH₄]⁴⁻, CO₃²⁻, [CoH₅]⁴⁻, éthylène = 2 CH₂ | méthode des orbitales de fragments (molécules) : diagramme d'interaction, diagramme d'OM | 1 h |
| [`07_fragments` (surface)](07_fragments/README_surface.md) | CO sur Ni(100) | molécules en surface : donation / rétrodonation, DOS projetée sur les orbitales de CO, FCO | 45 min |
| [`08_graphene`](08_graphene/README.md) | graphène décrit par ses deux vecteurs de répétition (sans vide) | calcul 2D : k à deux composantes, zone de Brillouin hexagonale ; bandes σ et π, cône de Dirac | 45 min |
| [`09_huckel`](09_huckel/TP_Huckel.md) | systèmes π (polyènes, annulènes, hétérocycles, imidazoles, aromatiques) | Hückel simple et eHT π dans la page `/huckel` : délocalisation, aromaticité, charges, indices de Fukui, Woodward–Hoffmann, cycloadditions | 3 h (2 sujets sur 4) |

## Lancer un exemple

Depuis le dossier de l'exemple :

```bash
cd examples/02_fluor_cubique
../../scripts/eht-run F_cubique.POSCAR --kmesh 25 25 25 --pdos orbital --rcut 2.1 --cohp
```

La commande exacte est donnée dans chaque fiche. Avec l'interface `eht-gui`, on charge le POSCAR et on reporte
les mêmes réglages dans le formulaire : les TP 2 à 6 s'y font (le TP 1 part d'entrées bind écrites à la main). Les fichiers `*.parms` (Na, Si, graphite) contiennent les paramètres eHT
ajustés de l'article. On les passe par `--params` (dans `eht-gui` : « Paramètres eHT ajustés », carte 1), qui les écrit dans l'entrée bind (section `Parameters`).

## Valeurs de référence

Toutes les valeurs des fiches ont été recalculées le 28/11/2026 avec bind (YAeHMOP, commit 4ded45b), les
paramètres indiqués et les grilles de k de l'article. Les intégrales de PDOS jusqu'à E_F sont faites avec
σ = 0,05 eV.

| Grandeur | Article | Ici |
|---|---|---|
| Diamant, E_F (grille 20³) | −9,35545 eV | −9,3566 eV |
| Diamant, gap | 5 eV, en Γ | 4,97 eV, direct en Γ |
| Graphite, électrons s / p_x+p_y / p_z à E_F | 4,94 / 7,01 / 4,04 | 5,00 / 7,00 / 4,00 |
| Graphite, rapport (p_x+p_y)/s | 1,42 | 1,40 |
| F cubique, électrons s / p à E_F | 2 / 5 | 2,00 / 5,00 |
| Chaîne H, COOP 2ᵉˢ voisins | liant en bas et en haut de bande, anti-liant au milieu | idem |

Écarts connus : l'article utilise la maille de graphite d'Avogadro et ses propres paramètres de lissage ; la
maille du sodium n'y est pas précisée (ici a = 4,29 Å).

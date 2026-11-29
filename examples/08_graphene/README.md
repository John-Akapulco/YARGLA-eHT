# Graphène : une couche sans vide (2D)

Le fichier `graphene.xyz` ne contient que les deux atomes du motif. Sa ligne de commentaire donne les deux vecteurs de
répétition de la couche (en Å) :

```
vectors="2.46 0 0; -1.23 2.130422 0"
```

Le calcul est donc 2D : bind reçoit `Lattice 2` et ces deux vecteurs seulement, sans troisième vecteur ni vide. Les
points k ont deux composantes ; la zone de Brillouin est un hexagone plan, parcouru selon Γ–M–K–Γ.

En ligne de commande :

```
eht-run -n graphene graphene.xyz --format xyz --cohp
```

À observer :

1. La séparation des bandes σ (sp², dans le plan) et π (pz, perpendiculaires au plan) : la PDOS par orbitale
   (`--pdos orbital`) isole C-pz.
2. Les bandes π et π* se touchent au point K, au niveau de Fermi : le graphène est un semi-métal (cône de Dirac).
3. Comparez avec le graphite (exemple 06) : l'empilement des couches élargit légèrement les bandes π le long de
   Γ–A ; dans le plan, la structure est presque celle du graphène.

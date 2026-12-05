# Charges de Mulliken et de Löwdin (EHT, paramètres de eht_parms.dat)

Calcul : `cd yaehmop_react && PYTHONPATH=src:tests python docs/charges.py` (réécrit ce fichier). Géométries : `tests/data` (RDKit/MMFF94 ; CO₂ linéaire, C=O 1,16 Å).

| molécule | atome ou liaison | Q Mulliken | Q Löwdin | Wiberg (Löwdin) / Mayer |
|---|---|---|---|---|
| h2o | O1 | -0.835 | -0.664 | |
| h2o | H2 | +0.417 | +0.332 | |
| h2o | O1–H2 | | | 0.889 / 0.818 |
| nh3 | N1 | -0.704 | -0.517 | |
| nh3 | H2 | +0.235 | +0.172 | |
| nh3 | N1–H2 | | | 0.970 / 0.937 |
| co2 | O1 | -0.777 | -0.619 | |
| co2 | C2 | +1.554 | +1.238 | |
| co2 | O1–C2 | | | 1.774 / 1.663 |
| benzene | C1 | -0.026 | -0.001 | |
| benzene | H7 | +0.026 | +0.001 | |
| benzene | C1–C2 | | | 1.443 / 1.428 |
| benzene | C1–H7 | | | 0.981 / 0.970 |

Lecture : les charges de Löwdin sont plus faibles que celles de Mulliken (|Q| réduit d'environ 20 à 30 % sur O, N et
le C de CO₂ ; presque nulles pour le benzène), car l'orthogonalisation symétrique répartit les populations de
recouvrement autrement que le partage à parts égales de Mulliken. Signes et ordre des électronégativités sont
conservés. Indices de liaison : Wiberg (base de Löwdin) et Mayer concordent à 0,1 près (C=O de CO₂ ≈ 1,7 ;
C–C du benzène ≈ 1,43). Ce restent des conventions : leurs valeurs absolues dépendent des VSIP et des exposants de
Slater de l'EHT.

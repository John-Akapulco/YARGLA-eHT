# Formules et conventions de `yaehmop_react`

Toutes les énergies sont en eV, les distances en Å. Les indices d'atomes sont comptés à partir de 1 dans les sorties
(JSON, CSV, tableaux) et à partir de 0 dans l'API Python.

## 1. Socle (core.py)

- Problème généralisé H C = S C ε, résolu par `scipy.linalg.eigh(H, S)` ; C en colonnes, Cᵀ S C = 1.
- H et S viennent des fichiers binaires de bind (`Dump Hamil`, `Dump Overlap`), en double précision. H est construit
  par bind avec la formule de Wolfsberg–Helmholz **pondérée** : H_ij = K' S_ij (H_ii + H_jj)/2, avec
  K' = K + Δ² + Δ⁴(1 − K), Δ = (H_ii − H_jj)/(H_ii + H_jj) et K = 1,75. On la reconstruit à 10⁻¹⁴ eV près.
- S^{1/2} = U s^{1/2} Uᵀ (diagonalisation de S ; on refuse s_min ≤ 10⁻⁸). C̃ = S^{1/2} C est orthonormée.
- **Occupations** : aufbau par niveau. Deux OM consécutives sont dans le même niveau si leurs énergies diffèrent de
  moins de `deg_tol` (10⁻³ eV par défaut). Un niveau partiellement rempli partage ses électrons également entre ses OM.
  Les densités sont alors des moyennes sur le sous-espace dégénéré, indépendantes de la base que choisit eigh.
  - Spin : règle de Hund par défaut. Sinon on impose 2S, et les électrons α et β sont placés séparément.
- **Écart à bind** : bind stocke les énergies en simple précision (`float *energy`, bind.h) et ne tient pour
  dégénérés que des niveaux à moins de 10⁻⁶ eV (`DEGEN_TOL`). Les ε recalculés coïncident avec les siens à la
  précision float, soit |Δε| ≤ |ε| · 2⁻²⁴ ≈ 2·10⁻⁶ eV à 30 eV. Le critère « 10⁻⁶ eV » du plan n'est donc vérifiable
  qu'à cette précision. Pour retrouver exactement les charges de bind en couche ouverte, il faut `deg_tol = 1e-6`.

- **Contrôle en double précision** : `rdkit.Chem.rdEHTTools` embarque le même YAeHMOP. Ses H et S sont identiques à
  ceux de bind, et ses énergies (double précision) coïncident avec eigh(H, S) à 10⁻¹³ eV : le critère 10⁻⁶ eV est
  ainsi vérifié strictement (`tests/test_rdkit.py`).

## 2. Populations (population.py)

| Grandeur | Formule |
|---|---|
| population de Mulliken q_A | Σ_i n_i Σ_{μ∈A} C_μi (S C)_μi |
| population de Löwdin q_A | Σ_i n_i Σ_{μ∈A} C̃_μi² |
| charge nette Q_A | Z_A − q_A (Z_A : électrons de valence, colonne Nvalen de eht_parms.dat) |
| densité de Löwdin | P̃ = C̃ diag(n) C̃ᵀ ; P̃² = 2P̃ en couche fermée |
| indice de Wiberg (base de Löwdin) | W_AB = Σ_{μ∈A, ν∈B} P̃_μν² ; couche ouverte : 2 Σ (P̃^α_μν² + P̃^β_μν²) |
| ordre de Mayer | B_AB = Σ_{μ∈A, ν∈B} (PS)_μν (PS)_νμ ; couche ouverte : 2 Σ [(P^αS)_μν(P^αS)_νμ + (P^βS)_μν(P^βS)_νμ] |

La comparaison sur H₂O, NH₃, CO₂ et le benzène est dans `docs/charges.md`.

## 3. Réactivité globale (global_cdft.py)

Le théorème de Koopmans est exact en EHT non autocohérente : avec les orbitales gelées, E(N ± 1) − E(N) vaut ∓ε.

| Nom | Formule |
|---|---|
| IP, EA | −ε_HO, −ε_BV |
| χ, μ | (IP + EA)/2, −χ |
| η | (IP − EA)/2 (Parr–Pearson, `eta: half`, défaut) ; IP − EA (`eta: full`) |
| S | 1/(IP − EA) dans les deux conventions (1/(2η) ou 1/η) |
| ω | μ²/(2η), avec le η de la convention choisie (Parr, Szentpály, Liu 1999) |
| ω⁺, ω⁻ | (IP + 3EA)²/(16(IP − EA)), (3IP + EA)²/(16(IP − EA)) (Gázquez, Cedillo, Vela 2007) |
| ΔN_max | −μ/η |
| ΔN_AB | (μ_B − μ_A)/(η_A + η_B), > 0 : A reçoit des électrons de B |
| N (Domingo) | ε_HO − ε_HO(référence) ; il faut donner `ref_homo` (en général la HO du TCE au même niveau EHT) |

La convention de η change ω (d'un facteur 2) et ΔN_max. Elle ne change pas S. Elle est écrite dans chaque sortie
(`eta_convention`). En couche ouverte, l'écart HO–BV est nul, et S, ω et ΔN_max valent `null`.

## 4. Réactivité locale (local.py)

Avec les orbitales gelées, q(N) − q(N − 1) est la densité de la HO, et q(N + 1) − q(N) celle de la BV.

- ρ_A(i) = Σ_{μ∈A} C̃_μi² (Löwdin, défaut) ou Σ_{μ∈A} C_μi (S C)_μi (Mulliken). Σ_A ρ_A(i) = 1 dans les deux cas.
- f⁻_A et f⁺_A : moyenne de ρ_A sur les OM du niveau HO (respectivement BV) ; f⁰ = (f⁺ + f⁻)/2.
- Descripteur dual Δf = f⁺ − f⁻ : positif pour un site électrophile, négatif pour un site nucléophile.
- s^±_A = S f^±_A, s⁰_A = S f⁰_A ; ω⁺_A = ω f⁺_A, ω⁻_A = ω f⁻_A (avec le ω global de Parr, comme dans la spécification).
- **Couche ouverte** : le niveau HO et le niveau BV sont tous deux la SOMO, donc f⁺ = f⁻. L'EHT n'a pas de séparation
  de spin.
- **Option π** (`pi: true`), pour les molécules planes :
  - n est la normale au plan moyen des atomes lourds (SVD) ;
  - le poids π d'une OM est w_π = Σ_A (n · c̃_A,p)², en base de Löwdin ;
  - une OM est π si w_π > 0,5 ;
  - la HO π est la plus haute OM π occupée, la BV π la plus basse OM π vide.
  - Sans cette option, la HO de la pyridine ou de l'acroléine est le doublet n de l'hétéroatome (orbitale σ), alors
    que le Hückel simple ne voit que le système π.
  - La sortie donne l'écart au plan (`plane_deviation_A`) : l'aniline (NH₂ pyramidal) s'écarte de 0,06 Å.

### Écart à une tendance annoncée : l'acroléine

- La spécification attend « f⁺ maximal en C4, puis C2 ». C'est ce que donne le Hückel simple (h_O = 1, k_CO = 1) :
  f⁺(C4) = 0,43, f⁺(C2) = 0,33.
- L'EHT, en Löwdin comme en Mulliken, inverse l'ordre : f⁺(C2) = 0,47, f⁺(C4) = 0,36, f⁺(C3) = 0,05, f⁺(O) = 0,12.
  La BV π* y est plus polarisée vers le carbone du carbonyle.
- Le test vérifie seulement que C2 et C4 sont les deux sites dominants.

## 5. Réponse et réactivité avancée (response.py)

### Polarisabilités atome-atome

pol[A, B] = ∂q_B/∂δ_A. Ici q est la population de Löwdin, et δ_A > 0 monte les niveaux de A. La somme sur les
états s'écrit, avec V = ∂H/∂δ_A dans la base des OM et ρ_B(i, j) = Σ_{ν∈B} C̃_νi C̃_νj :

    pol[A, B] = Σ_{i≠j, ε_i≠ε_j} 2 n_i V_ji ρ_B(i, j)/(ε_i − ε_j)
              = 4 Σ_{i occ} Σ_{a vide} V_ai ρ_B(i, a)/(ε_i − ε_a)      (couche fermée)

Trois modes, chacun validé contre la différence finie de son propre hamiltonien (pas ±10⁻³ eV). L'écart relatif
mesuré est de 10⁻⁸ environ, le critère étant 10⁻⁴.

| mode | perturbation | V_ai | symétrique |
|---|---|---|---|
| `lowdin` (défaut, formule de la spécification) | H̃ = S^{-1/2} H S^{-1/2}, OA orthogonalisées de A | Σ_{μ∈A} C̃_μa C̃_μi | oui |
| `hii` | H_μμ bruts de A, H_ij inchangés | Σ_{μ∈A} C_μa C_μi | non |
| `full_response` | H_μμ de A, H_ij recalculés par WH pondéré | Cᵀ (∂H/∂δ_A) C | non |

Avec ces conventions, pol[A, A] < 0 et Σ_B pol[A, B] = 0 (la charge totale est conservée).

### Superdélocalisabilités

    S_E[A] = 2 Σ_{i occ} (n_i/2) ρ_A(i)/(ε_R − ε_i)
    S_N[A] = 2 Σ_{a vide} (1 − n_a/2) ρ_A(a)/(ε_a − ε_R)
    S_R = (S_E + S_N)/2                                    (eV⁻¹, Löwdin)

- ε_R vaut par défaut le milieu du gap HO–BV (le gap π avec l'option π).
- La valeur absolue dépend de ε_R : seul le classement des sites est significatif.
- Quand ε_R → ε_HO, S_E normalisé tend vers f⁻ (vérifié par un test).

### Énergies de localisation (EXPÉRIMENTAL)

- On retire de la base l'orbitale réactive de A : la combinaison p_n = n · (p_x, p_y, p_z), normale au plan. Les deux
  combinaisons p restantes, dans le plan, sont gardées.
- Le résidu porte N − k électrons :
  - k = 2 pour L⁺ (attaque électrophile) ;
  - k = 0 pour L⁻ (attaque nucléophile) ;
  - k = 1 pour L• (attaque radicalaire).
- La formule est :

      L[A] = E_el(résidu, N − k) + k H_pp(A) − E_el(molécule, N),      E_el = Σ_i n_i ε_i

- **Choix de signe et de référence** : la spécification écrit L⁺ = E(molécule) − E(résidu, N − 2). Cette expression
  vaut 2 H_pp(A) − L⁺ :
  - elle est dominée par l'énergie des deux électrons retirés (environ −23 eV pour un carbone) ;
  - elle est d'autant plus grande que le site est réactif, ce qui inverse le sens habituel d'une énergie de
    localisation (anthracène 9 < naphtalène α < benzène).

  On compte donc les k électrons sortis du système conjugué à l'énergie H_pp de l'orbitale retirée. C'est l'équivalent EHT de la référence α = 0 du Hückel simple, où
  L⁺ = E_π(résidu) − E_π(molécule) en unités de |β|. Plus L est petit, plus le site est réactif.
- Résultats :
  - L⁺ : anthracène C9 2,12 eV < naphtalène C1 2,84 eV < benzène 3,49 eV ;
  - pyridine : C3 3,54 eV < C2 3,71 eV < C4 4,36 eV (substitution électrophile en 3).
- La géométrie reste figée et il n'y a pas de répulsion électronique : seul l'ordre des sites est interprétable.

## 6. Solides (solid.py)

- L'entrée est écrite par `scripts/poscar2bind.py` (maillage Γ, réduit par renversement du temps seulement). H(k) et
  S(k) sont complexes.
- Stockage : partie réelle dans le triangle supérieur, imaginaire dans l'inférieur. Le signe de la partie imaginaire
  n'affecte ni les ε ni les |C̃|². La lecture est validée en retrouvant, à chaque point k, les énergies et le niveau
  de Fermi de bind, ainsi que ses charges moyennes.
- Poids w_k normalisés ; ρ_A(k, i) = Σ_{μ∈A} |C̃_μi(k)|².
- Remplissage : tous les états (k, i) par énergie croissante, chacun avec 2 w_k électrons. Les états à moins de
  deg_tol au niveau de Fermi se partagent les électrons restants.
- Q_A = Z_A − Σ_k w_k Σ_i n_ki ρ_A(k, i).
- N = Σ Z − charge. Pour un métal, bind compte ses électrons en simple précision (« 3.000085 electrons » pour Al) :
  ses charges moyennes ne sont alors neutres qu'à 10⁻⁴ près.
- **Isolant** :
  - f⁻_A = Σ_{ε ∈ [VBM − w, VBM]} w_k ρ_A / Σ w_k ;
  - f⁺_A : même formule sur [CBM, CBM + w] ;
  - w = 0,2 eV par défaut.
- **Métal** (état partiellement rempli ou gap < 10⁻³ eV) : gaussienne de largeur σ = 0,1 eV.
  - LDOS_A(E_F) = 2 Σ_k w_k Σ_i ρ_A g_σ(ε − E_F), en états/eV/maille, deux spins ;
  - mollesse globale S = DOS(E_F) = Σ_A LDOS_A ;
  - mollesse locale s_A = LDOS_A(E_F) ;
  - f⁰_A = s_A/S.
  - La spécification écrit « s_A ≈ LDOS_A/DOS » : c'est f⁰_A, sans unité. On donne les deux.
- **NaCl avec les paramètres standard** : gap EHT de 26 eV, car les orbitales diffuses de Na forment des bandes
  antiliantes très hautes. Les tendances restent justes : f⁻ = 0,99 sur Cl, f⁺ surtout sur Na. Les charges valent
  ±0,09 en Löwdin et ±0,57 en Mulliken.

## Références

- R. Hoffmann, *J. Chem. Phys.* 39, 1397 (1963) ; J. H. Ammeter, H.-B. Bürgi, J. C. Thibeault, R. Hoffmann,
  *J. Am. Chem. Soc.* 100, 3686 (1978) (Wolfsberg–Helmholz pondéré).
- P.-O. Löwdin, *J. Chem. Phys.* 18, 365 (1950) ; K. B. Wiberg, *Tetrahedron* 24, 1083 (1968) ; I. Mayer,
  *Chem. Phys. Lett.* 97, 270 (1983).
- R. G. Parr, W. Yang, *J. Am. Chem. Soc.* 106, 4049 (1984) (fonction de Fukui) ; C. Morell, A. Grand,
  A. Toro-Labbé, *J. Phys. Chem. A* 109, 205 (2005) (descripteur dual).
- R. G. Parr, L. v. Szentpály, S. Liu, *J. Am. Chem. Soc.* 121, 1922 (1999) (ω) ; J. L. Gázquez, A. Cedillo,
  A. Vela, *J. Phys. Chem. A* 111, 1966 (2007) (ω⁺, ω⁻) ; L. R. Domingo et al., *J. Org. Chem.* 73, 4615 (2008) (N).
- K. Fukui, T. Yonezawa, C. Nagata, *J. Chem. Phys.* 27, 1247 (1957) (superdélocalisabilité) ;
  C. A. Coulson, H. C. Longuet-Higgins, *Proc. R. Soc. A* 191, 39 (1947) (polarisabilités) ;
  G. W. Wheland, *J. Am. Chem. Soc.* 64, 900 (1942) (énergies de localisation).

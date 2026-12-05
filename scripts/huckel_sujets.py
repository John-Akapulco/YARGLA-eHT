#!/usr/bin/env python3
"""Sujets d'étude Hückel simple (Licence) : calcule toutes les valeurs citées et écrit les données des pages.

  python scripts/huckel_sujets.py          → examples/09_huckel/sujets.json, examples/09_huckel/molecules_sujets.json

Chaque nombre des pages /huckel/sujets vient d'un calcul de scripts/huckel.py fait ici (paramètres de Streitwieser,
ceux de la page /huckel) : rien n'est recopié de mémoire. Les valeurs expérimentales citées sont des ordres de
grandeur de la littérature, signalés comme tels dans les pages.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import huckel as H                       # noqa: E402
import huckel_molecules as HM            # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "examples" / "09_huckel"
MOL = HM.molecules()
_R = {}


def R(key, **params):
    k = (key, json.dumps(params, sort_keys=True))
    if k not in _R:
        _R[k] = H.run_huckel(MOL[key], params=params or None)
    return _R[k]


def n(v, d=3, sign=False):
    """Nombre à la française : virgule décimale, signe moins typographique."""
    if v is None:
        return "—"
    v = float(v)
    if abs(v) < 0.5 * 10 ** -d:
        v = 0.0
    s = f"{v:+.{d}f}" if sign else f"{v:.{d}f}"
    return s.replace("-", "−").replace(".", ",")


def lab(key, m):
    names = MOL[key].get("numerotation")
    return names[m] if names else f"C{m + 1}"


def bond_p(key, a, b):
    r = R(key)
    for (i, j, _), p in zip(r.bonds, r.p):
        if {i, j} == {a, b}:
            return p
    raise KeyError((key, a, b))


def link(key, label=None, extra=""):
    return {"mol": key, "label": label or MOL[key]["titre"], "extra": extra}


def cli(key, more=""):
    return f"python scripts/huckel.py examples/09_huckel/molecules_sujets.json --key {key}{more}"


CATS = [
    ("energie", "1. Descripteurs énergétiques", "Énergies des OM, énergie de délocalisation, écart HO–BV, potentiels d'ionisation."),
    ("population", "2. Population et structure électronique", "Charges π, ordres de liaison, valence libre, moment dipolaire, coefficients."),
    ("locale", "3. Réactivité locale", "Indices de Fukui, superdélocalisabilités, énergies de localisation, polarisabilités."),
    ("globale", "4. Réactivité globale", "Dureté, mollesse et électrophilie (DFT conceptuelle à la Hückel)."),
    ("radicaux", "5. Radicaux et RPE", "Densité de spin et relation de McConnell."),
    ("topologie", "6. Aromaticité et topologie", "Règle de Hückel, dégénérescences, structures de Kekulé, indices de graphe."),
]


def subjects():
    S = []

    # ================================================================ 1. énergétiques
    pol = [2, 4, 6, 8, 10]
    gaps = [R(f"polyene{k}").gap for k in pol]
    exp_nm = {2: 165, 4: 217, 6: 258}
    S.append(dict(
        key="polyenes-gap", cat="energie", titre="Écart HO–BV des polyènes linéaires",
        resume="Pourquoi l'absorption se déplace vers le visible quand la conjugaison s'allonge.",
        molecules=[link(f"polyene{k}") for k in pol],
        problematique="L'éthylène absorbe dans l'UV lointain, le β-carotène (11 doubles liaisons conjuguées) est orange. "
                      "On cherche à relier la longueur de la chaîne conjuguée à l'énergie de la transition π→π*.",
        hypotheses=["Modèle π seul, Hückel simple : toutes les liaisons C–C ont le même β (pas d'alternance des longueurs).",
                    "La transition la plus basse est HO → BV ; son énergie est approchée par l'écart orbitalaire (x_HO − x_BV)|β|."],
        questions=["Pour C₂H₄ à C₁₀H₁₂, relever x_HO et x_BV et calculer l'écart en unités de |β|.",
                   "Tracer l'écart en fonction de 1/N (N : nombre de carbones). Quelle loi obtient-on ?",
                   "Avec |β| = 2,7 eV, convertir en longueur d'onde. Comparer aux valeurs expérimentales (butadiène 217 nm, hexatriène 258 nm).",
                   "Que prévoit le modèle pour une chaîne infinie ? Est-ce réaliste ?"],
        mise_en_oeuvre=["Charger chaque polyène (liens ci-dessous) ; panneau 2 : diagramme d'énergie, x_HO et x_BV.",
                        "Panneau 5 : « écart HO–BV » donne directement l'écart, l'énergie en eV et λ (β réglable).",
                        "En ligne de commande : " + cli("polyene6", " --beta -2.7")],
        tableau={"entetes": ["N (carbones)", "x_HO", "x_BV", "écart (|β|)", "λ (nm, |β| = 2,7 eV)", "λ exp. (nm)"],
                 "lignes": [[str(k), n(R(f"polyene{k}").orbital_energies[R(f"polyene{k}").homo]),
                             n(R(f"polyene{k}").orbital_energies[R(f"polyene{k}").lumo]), n(g),
                             n(R(f"polyene{k}").lambda_nm, 0), str(exp_nm.get(k, "—"))] for k, g in zip(pol, gaps)]},
        analyse=[f"L'écart diminue régulièrement : {', '.join(n(g, 2) for g in gaps)} |β| de C₂ à C₁₀. "
                 "Pour une chaîne de N atomes, x_k = 2 cos(kπ/(N+1)) : l'écart vaut 4 sin(π/(2(N+1))), soit ≈ 2π/N pour N grand (loi en 1/N).",
                 "La tendance (déplacement bathochrome) est correcte ; les valeurs absolues dépendent du β choisi : un seul β ne reproduit pas toute la série.",
                 "Pour N → ∞, le modèle prévoit un écart nul (un métal). Le polyacétylène réel garde un écart d'environ 1,5 eV, "
                 "car ses liaisons alternent (voir le sujet « Polarisabilité de liaison ») : limite d'un β unique."]))

    dk = ["benzene", "cyclobutadiene", "anthracene", "phenanthrene"]
    S.append(dict(
        key="delocalisation", cat="energie", titre="Énergie de délocalisation : stabilité relative",
        resume="Benzène, cyclobutadiène, anthracène et phénanthrène : qui est stabilisé par la délocalisation ?",
        molecules=[link(k) for k in dk],
        problematique="Le benzène est exceptionnellement stable, le cyclobutadiène n'existe qu'à basse température, "
                      "et des deux isomères C₁₄H₁₀ le phénanthrène est le plus stable. Peut-on le prévoir par le calcul ?",
        hypotheses=["DE = E_π − E_π(référence localisée) ; pour un hydrocarbure, la référence est faite de doubles liaisons isolées (éthylènes), chacune d'énergie 2α + 2β.",
                    "β < 0 : DE > 0 signifie une stabilisation."],
        questions=["Calculer E_π et DE pour le benzène et le cyclobutadiène. Conclure.",
                   "Calculer DE pour l'anthracène et le phénanthrène (mêmes atomes, mêmes électrons). Lequel est le plus stable ?",
                   "Le cyclobutadiène a-t-il une couche fermée ? Quelle conséquence pour sa géométrie ?"],
        mise_en_oeuvre=["Panneau 5 : lignes « E_π », « E_π localisée » et « DE ».", "En ligne de commande : " + cli("phenanthrene")],
        tableau={"entetes": ["molécule", "N_π", "E_π (β)", "DE (|β|)", "multiplicité"],
                 "lignes": [[MOL[k]["titre"], str(R(k).n_pi), n(R(k).E_pi), n(R(k).DE), str(R(k).multiplicity)] for k in dk]},
        analyse=[f"Benzène : DE = {n(R('benzene').DE)} |β| (valeur classique 2β) ; cyclobutadiène : DE = {n(R('cyclobutadiene').DE)} : aucune stabilisation, "
                 "et deux électrons célibataires dans deux OM non liantes dégénérées (triplet en Hückel) : la molécule se déforme en rectangle (Jahn–Teller).",
                 f"Phénanthrène : DE = {n(R('phenanthrene').DE)} > anthracène {n(R('anthracene').DE)} |β| : le phénanthrène est plus stable, "
                 "ce qu'on observe (enthalpies de formation ; l'anthracène est aussi le plus réactif)."]))

    ac = [f"acene{k}" for k in range(1, 6)]
    S.append(dict(
        key="de-par-electron", cat="energie", titre="DE par électron : limite du descripteur (acènes)",
        resume="DE/N_π mesure-t-elle l'aromaticité du benzène au pentacène ?",
        molecules=[link(k) for k in ac],
        problematique="Du benzène au pentacène, la réactivité augmente (le pentacène s'oxyde à l'air). "
                      "Un bon indice d'aromaticité par électron devrait donc diminuer le long de la série.",
        hypotheses=["DE/N_π : énergie de délocalisation par électron π, référence éthylène.",
                    "REPE de Hess et Schaad : même idée, mais la référence est un polyène dont les énergies de liaison dépendent du type de liaison (ce qui retire la délocalisation « normale » des polyènes)."],
        questions=["Relever DE/N_π et REPE pour les 5 acènes.", "Comment varient-ils ? Lequel suit la réactivité observée ?",
                   "Calculer DE/N_π et REPE pour l'hexatriène. Pourquoi la REPE d'un polyène est-elle ≈ 0 ?"],
        mise_en_oeuvre=["Panneau 5 : « DE par électron π » et « REPE (Hess–Schaad) ».", "En ligne de commande : " + cli("acene5")],
        tableau={"entetes": ["acène", "cycles", "DE (|β|)", "DE/N_π", "REPE (|β|)"],
                 "lignes": [[MOL[k]["titre"], str(i + 1), n(R(k).DE), n(R(k).DE_per_electron), n(R(k).REPE)] for i, k in enumerate(ac)]
                 + [["hexatriène (polyène)", "0", n(R("hexatriene").DE), n(R("hexatriene").DE_per_electron), n(R("hexatriene").REPE)]]},
        analyse=[f"DE/N_π augmente ({', '.join(n(R(k).DE_per_electron) for k in ac)}) : contre-intuitif, car une partie de la DE est la délocalisation qu'a déjà un polyène (hexatriène : {n(R('hexatriene').DE_per_electron)}).",
                 f"La REPE diminue ({', '.join(n(R(k).REPE) for k in ac)}) : l'aromaticité par électron baisse du benzène au pentacène, en accord avec la réactivité. "
                 "Une référence bien calibrée est indispensable ; DE seule ne mesure pas l'aromaticité."]))

    S.append(dict(
        key="acenes-gap", cat="energie", titre="Écart HO–BV des acènes : couleur et instabilité",
        resume="Pourquoi le tétracène est orange, le pentacène bleu-violet et instable.",
        molecules=[link(k) for k in ac],
        problematique="Benzène, naphtalène et anthracène sont incolores, le tétracène est orange, le pentacène bleu-violet et il s'oxyde ou se dimérise facilement.",
        hypotheses=["Énergie de la première transition ≈ écart (x_HO − x_BV)|β|.", "Un écart faible signale aussi une molécule facile à oxyder (HO haute) et à réduire (BV basse)."],
        questions=["Relever l'écart HO–BV des cinq acènes.", "Comparer à la série des polyènes : quelle famille voit son écart diminuer le plus vite ?",
                   "Relier écart, couleur et réactivité."],
        mise_en_oeuvre=["Panneau 2 : niveaux ; panneau 5 : « écart HO–BV » et λ.", "En ligne de commande : " + cli("acene4")],
        tableau={"entetes": ["acène", "x_HO", "écart (|β|)", "λ (nm, |β| = 2,7 eV)"],
                 "lignes": [[MOL[k]["titre"], n(R(k).orbital_energies[R(k).homo]), n(R(k).gap), n(R(k).lambda_nm, 0)] for k in ac]},
        analyse=[f"L'écart passe de {n(R('acene1').gap, 2)} à {n(R('acene5').gap, 2)} |β| : l'absorption glisse de l'UV vers le visible (tétracène, pentacène colorés).",
                 "La HO monte et la BV descend : le pentacène est à la fois bon donneur et bon accepteur, d'où sa réactivité (endoperoxyde avec O₂, dimérisation, Diels–Alder sur le cycle central).",
                 "Les λ calculés avec un seul β sont des ordres de grandeur ; seule la tendance est fiable."]))

    ipk = ["benzene", "naphtalene", "anthracene"]
    ip_exp = [9.24, 8.14, 7.44]
    xs = [R(k).orbital_energies[R(k).homo] for k in ipk]
    slope, icpt = np.polyfit(xs, ip_exp, 1)
    xa = R("aniline").orbital_energies[R("aniline").homo]
    S.append(dict(
        key="ip-koopmans", cat="energie", titre="Potentiels d'ionisation (Koopmans)",
        resume="Prévoir les potentiels d'ionisation d'une série d'aromatiques à partir de x_HO.",
        molecules=[link(k) for k in ipk] + [link("aniline")],
        problematique="Les potentiels d'ionisation mesurés en photoélectrons diminuent du benzène à l'anthracène. Le modèle de Hückel le reproduit-il ?",
        hypotheses=["Théorème de Koopmans : IP = −ε_HO = −α − x_HO β = −α + x_HO|β| (orbitales figées, pas de relaxation).",
                    "α et β sont inconnus : on cherche une relation linéaire IP = a + b·x_HO, de pente b = |β|."],
        questions=["Relever x_HO pour le benzène, le naphtalène et l'anthracène.",
                   "Tracer les IP expérimentaux (9,24 ; 8,14 ; 7,44 eV) en fonction de x_HO ; déterminer la pente et l'ordonnée à l'origine.",
                   "Prévoir l'IP de l'aniline et comparer à la valeur expérimentale (≈ 7,7 eV)."],
        mise_en_oeuvre=["Panneau 2 : énergie de la HO ; panneau 5 : IP (donner α et β pour l'avoir en eV).", "En ligne de commande : " + cli("anthracene")],
        tableau={"entetes": ["molécule", "x_HO", "IP exp. (eV)", "IP ajusté (eV)"],
                 "lignes": [[MOL[k]["titre"], n(x), n(e, 2), n(icpt + slope * x, 2)] for k, x, e in zip(ipk, xs, ip_exp)]
                 + [[MOL["aniline"]["titre"], n(xa), "≈ 7,7", n(icpt + slope * xa, 2)]]},
        analyse=[f"La droite IP = {n(icpt, 2)} + {n(slope, 2)}·x_HO (eV) passe très près des trois points : pente « |β| » ≈ {n(slope, 1)} eV.",
                 f"Aniline : x_HO = {n(xa)} (benzène 1,000) : le doublet de N relève la HO ; IP prévu {n(icpt + slope * xa, 1)} eV, du bon ordre (≈ 7,7 eV).",
                 "De même, x_BV corrèle avec les potentiels de réduction polarographiques des aromatiques (relation de Hoijtink). "
                 "Le β ainsi ajusté n'est valable que pour cette propriété."]))

    # ================================================================ 2. populations
    py, pr = R("pyridine"), R("pyrrole")
    S.append(dict(
        key="charges-heterocycles", cat="population", titre="Charges π de la pyridine et du pyrrole",
        resume="Contrôle de charge ou contrôle orbitalaire ? Deux hétérocycles qui ne réagissent pas où l'on croit.",
        molecules=[link("pyridine"), link("pyrrole")],
        problematique="La pyridine subit l'attaque des nucléophiles en 2 et 4 (réaction de Chichibabin) et la substitution électrophile, difficile, en 3. "
                      "Le pyrrole est substitué par les électrophiles en 2. Les charges π expliquent-elles ces sites ?",
        hypotheses=["N pyridinique : 1 électron π, h = 0,5, k = 1 ; N pyrrolique : 2 électrons π, h = 1,5, k = 0,8 (Streitwieser).",
                    "Q_μ = Z_μ − q_μ (électrons apportés − population π) ; un électrophile attaque l'atome le plus négatif (contrôle de charge), "
                    "ou celui où la HO est la plus grande (contrôle orbitalaire, f⁻)."],
        questions=["Relever Q_μ pour chaque atome de la pyridine. Quels carbones sont appauvris ?",
                   "Même question pour le pyrrole. Quel carbone devrait attaquer un électrophile d'après les charges ?",
                   "Relever f⁻ pour le pyrrole. Quel type de contrôle explique la substitution en C2 ?"],
        mise_en_oeuvre=["Panneau 3, onglet « Charges et indices de liaison π » ; panneau 5 : colonnes Q et f⁻.", "En ligne de commande : " + cli("pyrrole")],
        tableau={"entetes": ["atome", "Q (pyridine)", "f⁺ (pyridine)", "atome", "Q (pyrrole)", "f⁻ (pyrrole)"],
                 "lignes": [[lab("pyridine", m), n(py.Q[m], sign=True), n(py.f_plus[m]),
                             lab("pyrrole", m) if m < 5 else "", n(pr.Q[m], sign=True) if m < 5 else "", n(pr.f_minus[m]) if m < 5 else ""] for m in range(6)]},
        analyse=[f"Pyridine : Q(N1) = {n(py.Q[0], 2, True)}, Q(C2) = {n(py.Q[1], 2, True)}, Q(C4) = {n(py.Q[3], 2, True)}, Q(C3) ≈ 0 : "
                 "C2 et C4 sont appauvris (attaque nucléophile, Chichibabin) ; C3 est le moins pauvre, d'où la substitution électrophile en 3. Charges et f⁺ (C4, N, C2) concordent.",
                 f"Pyrrole : Q(C3) = {n(pr.Q[2], 2, True)} est plus négatif que Q(C2) = {n(pr.Q[1], 2, True)} : les charges prévoient C3, l'expérience donne C2. "
                 f"La HO est plus grande en C2 (f⁻ = {n(pr.f_minus[1], 2)} contre {n(pr.f_minus[2], 2)} en C3) : la substitution est sous contrôle orbitalaire (frontalier).",
                 f"N1 du pyrrole porte Q = {n(pr.Q[0], 2, True)} : il a cédé une partie de son doublet au cycle (d'où la faible basicité du pyrrole)."]))

    np_ = R("naphtalene")
    S.append(dict(
        key="ordres-liaison", cat="population", titre="Ordres de liaison π et longueurs de liaison",
        resume="Naphtalène, phénanthrène, butadiène : quelles liaisons sont courtes, lesquelles s'additionnent ?",
        molecules=[link("butadiene"), link("naphtalene"), link("phenanthrene")],
        problematique="Les liaisons C–C des aromatiques polycycliques n'ont pas toutes la même longueur ; la liaison C9–C10 du phénanthrène "
                      "additionne Br₂ ou OsO₄ comme une double liaison isolée (« région K »).",
        hypotheses=["Ordre de liaison π de Coulson p_μν = Σ n_i c_μi c_νi ; ordre total = 1 + p_μν.",
                    "Relation de Coulson : plus p_μν est grand, plus la liaison est courte (éthylène p = 1, 1,34 Å ; benzène p = 0,667, 1,40 Å)."],
        questions=["Relever p_μν pour le butadiène. Quelle liaison est la plus « double » ?",
                   "Relever p pour les liaisons C1–C2, C2–C3, C1–C8a et C4a–C8a du naphtalène. Classer les longueurs.",
                   "Repérer la liaison de plus grand ordre du phénanthrène. Interpréter sa réactivité."],
        mise_en_oeuvre=["Panneau 3, onglet « Charges et indices de liaison π » (valeurs sur les liaisons) ; panneau 5, tableau par liaison.",
                        "En ligne de commande : " + cli("phenanthrene", " --csv phen")],
        tableau={"entetes": ["molécule", "liaison", "p_μν", "longueur exp. (Å)"],
                 "lignes": [["butadiène", "C1–C2", n(bond_p("butadiene", 0, 1)), "1,34"], ["butadiène", "C2–C3", n(bond_p("butadiene", 1, 2)), "1,46"],
                            ["naphtalène", "C1–C2", n(bond_p("naphtalene", 0, 1)), "1,37"], ["naphtalène", "C2–C3", n(bond_p("naphtalene", 1, 2)), "1,42"],
                            ["naphtalène", "C1–C8a", n(bond_p("naphtalene", 0, 9)), "1,42"], ["naphtalène", "C4a–C8a", n(bond_p("naphtalene", 8, 9)), "1,42"],
                            ["phénanthrène", "C9–C10", n(bond_p("phenanthrene", 8, 9)), "1,35"]]},
        analyse=[f"Butadiène : liaisons terminales p = {n(bond_p('butadiene', 0, 1))}, centrale {n(bond_p('butadiene', 1, 2))} : la liaison centrale a un caractère partiellement double (rotation gênée).",
                 f"Naphtalène : C1–C2 ({n(bond_p('naphtalene', 0, 1))}) est la plus courte ; C2–C3 ({n(bond_p('naphtalene', 1, 2))}) et C4a–C8a ({n(bond_p('naphtalene', 8, 9))}) sont plus longues, comme mesuré.",
                 f"Phénanthrène : C9–C10 a le plus grand ordre ({n(bond_p('phenanthrene', 8, 9))}) : c'est presque une double liaison isolée, qui additionne Br₂ ou OsO₄ (région K).",
                 "Les longueurs expérimentales citées sont des valeurs arrondies de la littérature (ordre de grandeur)."]))

    an = R("anthracene")
    S.append(dict(
        key="valence-libre", cat="population", titre="Valence libre et attaque radicalaire",
        resume="Quelles positions du naphtalène et de l'anthracène réagissent avec un radical ?",
        molecules=[link("naphtalene"), link("anthracene")],
        problematique="L'anthracène réagit en 9,10 : photodimérisation, endoperoxyde avec O₂ singulet, Diels–Alder avec l'anhydride maléique.",
        hypotheses=["Valence libre de Coulson F_μ = √3 − Σ_ν p_μν : capacité de liaison π restante de l'atome (√3 : maximum, atome central du triméthylèneméthane).",
                    "Un radical attaque l'atome de plus grande valence libre."],
        questions=["Relever F pour les positions α (C1) et β (C2) du naphtalène.", "Relever F pour C1, C2 et C9 de l'anthracène. Quel site est attendu ?",
                   "Pourquoi les atomes de jonction ont-ils une valence libre très faible ?"],
        mise_en_oeuvre=["Panneau 3, onglet « Valence libre » ; panneau 5, colonne F.", "En ligne de commande : " + cli("anthracene")],
        tableau={"entetes": ["molécule", "position", "F"],
                 "lignes": [["naphtalène", "C1 (α)", n(np_.free_valence[0])], ["naphtalène", "C2 (β)", n(np_.free_valence[1])], ["naphtalène", "C4a (jonction)", n(np_.free_valence[8])],
                            ["anthracène", "C1", n(an.free_valence[0])], ["anthracène", "C2", n(an.free_valence[1])], ["anthracène", "C9 (méso)", n(an.free_valence[8])]]},
        analyse=[f"Naphtalène : F(α) = {n(np_.free_valence[0])} > F(β) = {n(np_.free_valence[1])} : attaque en α.",
                 f"Anthracène : F(C9) = {n(an.free_valence[8])}, la plus grande : les réactions en 9,10 sont attendues, et elles conservent deux cycles benzéniques intacts.",
                 f"Les atomes de jonction (F ≈ {n(np_.free_valence[8], 2)}) engagent trois liaisons π : il ne leur reste presque rien."]))

    az = R("azulene")
    S.append(dict(
        key="azulene-dipole", cat="population", titre="Azulène : un hydrocarbure polaire",
        resume="Pourquoi un hydrocarbure non alternant a-t-il un moment dipolaire ?",
        molecules=[link("azulene"), link("naphtalene", "naphtalène (isomère alternant)")],
        problematique="L'azulène (C₁₀H₈, bleu) a un moment dipolaire d'environ 1 D, son isomère le naphtalène (incolore) aucun.",
        hypotheses=["Moment dipolaire π μ = Σ Q_μ r_μ (charges π nettes sur les atomes, géométrie dessinée).",
                    "Théorème de Coulson–Rushbrooke : dans un hydrocarbure alternant neutre, toutes les charges π sont nulles. L'azulène (cycles à 5 et 7) n'est pas alternant."],
        questions=["Relever les charges Q des atomes de l'azulène et du naphtalène.", "Sommer les charges de chaque cycle de l'azulène. Proposer une forme limite ionique.",
                   "Comparer le moment dipolaire π calculé à la valeur expérimentale. Conclure sur le modèle."],
        mise_en_oeuvre=["Panneau 3, onglet « Charges » : charges et flèche du moment dipolaire π.", "En ligne de commande : " + cli("azulene")],
        tableau={"entetes": ["atome", "Q"], "lignes": [[lab("azulene", m), n(az.Q[m], sign=True)] for m in range(10)]},
        analyse=[f"Cycle à 5 (C1–C3, C3a, C8a) : charge totale {n(sum(az.Q[m] for m in (0, 1, 2, 8, 9)), 2, True)} ; cycle à 7 : {n(sum(az.Q[m] for m in range(3, 8)), 2, True)}. "
                 "Forme limite : anion cyclopentadiényle (6 e⁻ π) accolé à un cation tropylium (6 e⁻ π), deux cycles aromatiques.",
                 f"Moment dipolaire π calculé : {n(az.dipole_pi['norm_D'], 1)} D, contre ≈ 1 D mesuré : le sens est bon (cycle à 5 négatif) mais Hückel surestime fortement le transfert de charge, "
                 "car il néglige la répulsion entre électrons qui s'oppose à l'accumulation de charge. Les méthodes auto-cohérentes (PPP, ω-technique) corrigent ce défaut.",
                 "Naphtalène : toutes les charges sont nulles (alternant), moment nul."]))

    bu, hx = R("butadiene"), R("hexatriene")
    cH = lambda r: [c[r.homo] for c in r.C]
    cL = lambda r: [c[r.lumo] for c in r.C]
    S.append(dict(
        key="coefficients-wh", cat="population", titre="Coefficients des OM frontières et règles de Woodward–Hoffmann",
        resume="Prévoir la stéréochimie des électrocyclisations à partir des phases de la HO.",
        molecules=[link("butadiene"), link("hexatriene")],
        problematique="Par voie thermique, le butadiène se cyclise en cyclobutène par rotation conrotatoire des extrémités, l'hexatriène en cyclohexadiène par rotation disrotatoire. Pourquoi ?",
        hypotheses=["La liaison σ se forme entre les deux carbones terminaux, à partir de la HO (voie thermique) ou de la BV (voie photochimique, un électron promu).",
                    "Il faut que les lobes des extrémités qui se recouvrent soient de même phase."],
        questions=["Relever les coefficients des extrémités (C1, C_N) dans la HO et la BV du butadiène et de l'hexatriène.",
                   "Les phases des extrémités sont-elles égales ou opposées ? En déduire le mode de rotation (con- ou disrotatoire).",
                   "Que se passe-t-il par voie photochimique ?"],
        mise_en_oeuvre=["Panneau 2 : cliquer sur la HO puis la BV ; panneau 4 : analyse de Woodward–Hoffmann.", "En ligne de commande : " + cli("hexatriene")],
        tableau={"entetes": ["molécule", "OM", "c(C1)", "c(C_N)", "phases", "mode"],
                 "lignes": [["butadiène", "HO", n(cH(bu)[0]), n(cH(bu)[3]), "opposées", "conrotatoire (thermique)"],
                            ["butadiène", "BV", n(cL(bu)[0]), n(cL(bu)[3]), "égales", "disrotatoire (photochimique)"],
                            ["hexatriène", "HO", n(cH(hx)[0]), n(cH(hx)[5]), "égales", "disrotatoire (thermique)"],
                            ["hexatriène", "BV", n(cL(hx)[0]), n(cL(hx)[5]), "opposées", "conrotatoire (photochimique)"]]},
        analyse=["Butadiène (4 e⁻ π) : HO de phases terminales opposées ; pour réunir deux lobes de même signe, les extrémités tournent dans le même sens (conrotatoire).",
                 "Hexatriène (6 e⁻ π) : phases égales, rotation en sens opposés (disrotatoire). Par voie photochimique, c'est la BV qui compte et les modes s'inversent.",
                 f"L'amplitude terminale de la HO du butadiène ({n(abs(cH(bu)[0]))}) est la plus grande : ce sont aussi les extrémités qui réagissent en Diels–Alder ; "
                 "avec des substituants, les amplitudes inégales fixent la régiochimie (exemple chargeable au panneau 4)."]))

    # ================================================================ 3. réactivité locale
    q = R("quinoleine")
    S.append(dict(
        key="fukui-quinoleine", cat="locale", titre="Indices de Fukui f⁻ et f⁺ : quinoléine",
        resume="Où la quinoléine est-elle nitrée ? Où un nucléophile l'attaque-t-il ?",
        molecules=[link("quinoleine")],
        problematique="La nitration de la quinoléine donne les 5- et 8-nitroquinoléines (cycle benzénique) ; les nucléophiles (amidure, organolithiens) attaquent en 2 et 4 (cycle pyridinique).",
        hypotheses=["Approximation des orbitales figées : f⁻_μ = c²_μ,HO (attaque électrophile), f⁺_μ = c²_μ,BV (attaque nucléophile).",
                    "N1 pyridinique : h = 0,5, k = 1."],
        questions=["Relever f⁻ et f⁺ pour chaque atome.", "Quels carbones ont les plus grands f⁻ ? Les plus grands f⁺ ?",
                   "Comparer avec les charges Q : prévoient-elles les mêmes sites ?"],
        mise_en_oeuvre=["Panneau 5 : colonnes f⁻, f⁺ (le meilleur site carboné est en gras) ; panneau 3, onglet « Orbitales frontières » pour voir la HO et la BV.",
                        "En ligne de commande : " + cli("quinoleine")],
        tableau={"entetes": ["atome", "f⁻", "f⁺", "Q"], "lignes": [[lab("quinoleine", m), n(q.f_minus[m]), n(q.f_plus[m]), n(q.Q[m], sign=True)] for m in range(10)]},
        analyse=[f"f⁻ est maximal en C8 ({n(q.f_minus[7], 2)}) et C5 ({n(q.f_minus[4], 2)}), faible en C6 ({n(q.f_minus[5], 2)}) et C7 ({n(q.f_minus[6], 2)}) : nitration en 5 et 8, comme observé.",
                 f"f⁺ est maximal en C4 ({n(q.f_plus[3], 2)}), puis N1 ({n(q.f_plus[0], 2)}) et C2 ({n(q.f_plus[1], 2)}) : attaque nucléophile en 4 et 2 (l'attaque sur N n'aboutit pas à une substitution).",
                 "La HO est localisée sur le cycle benzénique, la BV sur le cycle pyridinique : chaque type de réactif choisit son cycle."]))

    S.append(dict(
        key="alternants-f0", cat="locale", titre="Hydrocarbures alternants : f⁺ = f⁻",
        resume="Peut-on distinguer site électrophile et site nucléophile dans le naphtalène ?",
        molecules=[link("naphtalene")],
        problematique="Le naphtalène est attaqué en α par les électrophiles, les nucléophiles (réduction de Birch) et les radicaux. Est-ce un hasard ?",
        hypotheses=["Théorème d'appariement (Coulson–Rushbrooke) : dans un hydrocarbure alternant, les OM vont par paires ±x avec les mêmes c² ; HO et BV ont donc les mêmes densités.",
                    "f⁰ = (f⁺ + f⁻)/2 : indice d'attaque radicalaire."],
        questions=["Relever f⁻, f⁺ et f⁰ aux positions α et β.", "Vérifier que Δf = f⁺ − f⁻ est nul partout.", "Que faut-il ajouter pour que les deux réactivités se distinguent ?"],
        mise_en_oeuvre=["Panneau 5 : colonnes f⁻, f⁺, f⁰, Δf.", "En ligne de commande : " + cli("naphtalene")],
        tableau={"entetes": ["position", "f⁻", "f⁺", "f⁰", "Δf"],
                 "lignes": [[lab("naphtalene", m), n(np_.f_minus[m]), n(np_.f_plus[m]), n(np_.f_zero[m]), n(np_.dual[m], sign=True)] for m in (0, 1, 8)]},
        analyse=[f"f⁺ = f⁻ en chaque atome : {n(np_.f_minus[0])} en α, {n(np_.f_minus[1])} en β, 0 aux jonctions (C4a, C8a, nœud de la HO).",
                 "Les trois réactivités (électrophile, nucléophile, radicalaire) se font en α ; seul un hétéroatome ou une charge (non alternant) peut les distinguer (voir quinoléine, azulène)."]))

    S.append(dict(
        key="dual-azulene", cat="locale", titre="Descripteur dual Δf : azulène",
        resume="Repérer d'un coup d'œil les sites nucléophiles et électrophiles d'un hydrocarbure non alternant.",
        molecules=[link("azulene")],
        problematique="L'azulène est substitué par les électrophiles en 1 et 3 (cycle à 5) et attaqué par les nucléophiles en 4, 6 et 8 (cycle à 7).",
        hypotheses=["Descripteur dual Δf = f⁺ − f⁻ : Δf > 0, site électrophile (accepte des électrons) ; Δf < 0, site nucléophile.", "Σ Δf = 0."],
        questions=["Relever Δf pour chaque atome.", "Repérer les sites de Δf le plus négatif et le plus positif. Comparer à l'expérience.", "Pourquoi Δf est-il nul dans le naphtalène ?"],
        mise_en_oeuvre=["Panneau 5 : colonne Δf.", "En ligne de commande : " + cli("azulene")],
        tableau={"entetes": ["atome", "f⁻", "f⁺", "Δf"], "lignes": [[lab("azulene", m), n(az.f_minus[m]), n(az.f_plus[m]), n(az.dual[m], sign=True)] for m in range(10)]},
        analyse=[f"Δf = {n(az.dual[0], 2, True)} en C1/C3 : sites nucléophiles (substitution électrophile en 1,3).",
                 f"Δf = {n(az.dual[3], 2, True)} en C4/C8 et {n(az.dual[5], 2, True)} en C6 : sites électrophiles (attaque nucléophile en 4, 6, 8). Le modèle retrouve les deux comportements.",
                 "Dans un alternant, f⁺ = f⁻ et Δf = 0 partout (sujet précédent)."]))

    a = R("aniline")
    bz = R("benzene")
    S.append(dict(
        key="superdeloc-aniline", cat="locale", titre="Superdélocalisabilité : orientation ortho/para de NH₂",
        resume="Pourquoi NH₂ active-t-il les positions ortho et para ?",
        molecules=[link("aniline"), link("benzene")],
        problematique="L'aniline est substituée par les électrophiles en ortho et para, beaucoup plus vite que le benzène.",
        hypotheses=["Superdélocalisabilité électrophile de Fukui S_E = 2 Σ_occ c²_μi / x_i : somme de toutes les OM occupées, chacune pondérée par l'inverse de son énergie (une perturbation au 2ᵉ ordre).",
                    "N de l'aniline : 2 électrons π, h = 1,5, k = 0,8."],
        questions=["Relever S_E pour C2 (ortho), C3 (méta), C4 (para) et pour le benzène.", "Quelles positions sont activées ? Lesquelles ne le sont pas ?",
                   "Quel indice utiliser pour une attaque nucléophile ?"],
        mise_en_oeuvre=["Panneau 3, onglet « Indices de Fukui » ou panneau 5, colonne S_E.", "En ligne de commande : " + cli("aniline")],
        tableau={"entetes": ["position", "S_E (aniline)", "S_E (benzène)"],
                 "lignes": [[lab("aniline", m), n(a.S_E[m]), n(bz.S_E[0])] for m in (1, 2, 3)]},
        analyse=[f"S_E(ortho) = {n(a.S_E[1])}, S_E(para) = {n(a.S_E[3])}, S_E(méta) = {n(a.S_E[2])} contre {n(bz.S_E[0])} pour le benzène : "
                 "ortho et para sont activés, méta est inchangé, comme le prévoient les formes limites où le doublet de N se délocalise en ortho et para.",
                 "Pour une attaque nucléophile, on utilise S_N (OM vacantes) ; pour une attaque radicalaire, S_R = (S_E + S_N)/2."]))

    S.append(dict(
        key="wheland-lplus", cat="locale", titre="Énergies de localisation de Wheland L⁺",
        resume="Classer les positions et les molécules selon leur réactivité vis-à-vis des électrophiles.",
        molecules=[link("benzene"), link("naphtalene"), link("anthracene")],
        problematique="L'anthracène est plus réactif que le naphtalène, lui-même plus réactif que le benzène ; le naphtalène est attaqué en α.",
        hypotheses=["Modèle de Wheland : l'intermédiaire σ (cation arénium) retire l'atome attaqué de la conjugaison ; deux électrons π partent dans la liaison σ.",
                    "L⁺_μ = E_π(molécule) − E_π(résidu sans μ, N_π − 2 électrons), en |β| : énergie perdue pour former l'intermédiaire. Plus L⁺ est petite, plus le site est réactif."],
        questions=["Expliquer pourquoi on refait une diagonalisation sans l'atome μ.", "Relever L⁺ pour le benzène, le naphtalène (α, β) et l'anthracène (C1, C2, C9).",
                   "Classer les sites. Comparer avec f⁻ : les deux indices donnent-ils le même ordre ?"],
        mise_en_oeuvre=["Panneau 5 : colonne L⁺ (plus petite valeur en gras).", "En ligne de commande : " + cli("anthracene")],
        tableau={"entetes": ["molécule", "position", "L⁺ (|β|)", "f⁻"],
                 "lignes": [["benzène", "C1", n(bz.L_plus[0]), n(bz.f_minus[0])], ["naphtalène", "C1 (α)", n(np_.L_plus[0]), n(np_.f_minus[0])],
                            ["naphtalène", "C2 (β)", n(np_.L_plus[1]), n(np_.f_minus[1])], ["anthracène", "C1", n(an.L_plus[0]), n(an.f_minus[0])],
                            ["anthracène", "C2", n(an.L_plus[1]), n(an.f_minus[1])], ["anthracène", "C9", n(an.L_plus[8]), n(an.f_minus[8])]]},
        analyse=[f"L⁺ : benzène {n(bz.L_plus[0], 2)} > naphtalène β {n(np_.L_plus[1], 2)} > naphtalène α {n(np_.L_plus[0], 2)} > anthracène C9 {n(an.L_plus[8], 2)} |β|.",
                 "Ordre de réactivité : anthracène (9) > naphtalène (α) > naphtalène (β) > benzène, comme observé. f⁻ donne ici le même ordre.",
                 "L⁺ décrit l'état de transition (intermédiaire de Wheland), f⁻ le réactif : L⁺ est en général plus fiable quand les deux divergent."]))

    S.append(dict(
        key="wheland-lmoins-lrad", cat="locale", titre="Énergies de localisation L⁻ et L· : nucléophiles et radicaux",
        resume="Étendre le modèle de Wheland aux attaques nucléophile (pyridine) et radicalaire (arènes).",
        molecules=[link("pyridine"), link("naphtalene"), link("anthracene")],
        problematique="La pyridine est attaquée par les nucléophiles en 2 et 4 ; le radical méthyle s'additionne bien plus vite à l'anthracène qu'au naphtalène et au benzène (affinités de Szwarc).",
        hypotheses=["L⁻ : le résidu sans l'atome attaqué garde les N_π électrons (le nucléophile apporte sa paire) ; L· : il en garde N_π − 1.",
                    "Pour un hydrocarbure alternant, L⁺ = L⁻ = L·."],
        questions=["Relever L⁻ pour C2, C3 et C4 de la pyridine. Classer.", "Relever L· pour le benzène, le naphtalène (α) et l'anthracène (C9).",
                   "Vérifier que L⁺ = L⁻ = L· pour le naphtalène."],
        mise_en_oeuvre=["Panneau 5 : colonnes L⁻ et L·.", "En ligne de commande : " + cli("pyridine")],
        tableau={"entetes": ["molécule", "position", "L⁻ (|β|)", "L· (|β|)"],
                 "lignes": [["pyridine", lab("pyridine", m), n(py.L_minus[m]), n(py.L_rad[m])] for m in (1, 2, 3)]
                 + [["benzène", "C1", n(bz.L_minus[0]), n(bz.L_rad[0])], ["naphtalène", "C1 (α)", n(np_.L_minus[0]), n(np_.L_rad[0])],
                    ["anthracène", "C9", n(an.L_minus[8]), n(an.L_rad[8])]]},
        analyse=[f"Pyridine : L⁻(C2) = {n(py.L_minus[1], 2)} ≈ L⁻(C4) = {n(py.L_minus[3], 2)} < L⁻(C3) = {n(py.L_minus[2], 2)} : attaque nucléophile en 2 et 4 (Chichibabin).",
                 f"L· : benzène {n(bz.L_rad[0], 2)} > naphtalène α {n(np_.L_rad[0], 2)} > anthracène C9 {n(an.L_rad[8], 2)} : même ordre que les affinités pour le radical méthyle mesurées par Szwarc.",
                 "Pour les alternants, les trois énergies de localisation sont égales : seul un hétéroatome les sépare."]))

    pa = bz.pol_aa[0]
    S.append(dict(
        key="polarisabilite-atome", cat="locale", titre="Polarisabilité atome-atome : transmission de l'effet inductif",
        resume="Comment un substituant électroattracteur redistribue-t-il la charge π du benzène ?",
        molecules=[link("benzene")],
        problematique="Un substituant inductif modifie l'électronégativité de l'atome qui le porte. Comment cette perturbation se propage-t-elle aux autres positions ?",
        hypotheses=["Polarisabilité de Coulson et Longuet-Higgins : π_μν = ∂q_μ/∂h_ν = 4 Σ_occ Σ_vac c_μi c_νi c_μa c_νa / (x_i − x_a), en 1/|β|.",
                    "Un substituant attracteur sur C1 augmente h_1 de δh > 0 : Δq_μ ≈ π_μ1 δh (perturbation au 1er ordre)."],
        questions=["Relever la ligne π_μ1 (μ = 1 à 6) du benzène.", "Interpréter le signe en ortho, méta, para.",
                   "Vérifier numériquement : changer h de l'atome 1 de 0,1 (tableau des paramètres) et comparer Δq à π_μ1 × 0,1."],
        mise_en_oeuvre=["Panneau 5 : colonne π_μμ (diagonale) ; la ligne complète est dans l'export JSON (pol_aa) ou en ligne de commande.",
                        "En ligne de commande : " + cli("benzene", " --out bz.json") + " puis lire pol_aa."],
        tableau={"entetes": ["position", "ipso (1)", "ortho (2, 6)", "méta (3, 5)", "para (4)"],
                 "lignes": [["π_μ1 (1/|β|)", n(pa[0]), n(pa[1], sign=True), n(pa[2], sign=True), n(pa[3], sign=True)]]},
        analyse=[f"π_11 = {n(pa[0])} > 0 : l'atome rendu plus électronégatif gagne de la densité π. Ortho ({n(pa[1], 2, True)}) et para ({n(pa[3], 2, True)}) en perdent ; méta ({n(pa[2], 2, True)}) presque rien.",
                 "La perturbation alterne de signe le long du cycle (polarisation alternée) : c'est la transmission de l'effet inductif par le système π, qui explique la désactivation ortho/para par un groupe attracteur et l'orientation méta qui en résulte.",
                 "Σ_μ π_μ1 = 0 : la charge totale est conservée."]))

    S.append(dict(
        key="autopolarisabilite", cat="locale", titre="Autopolarisabilité π_μμ",
        resume="Quel atome se laisse le plus facilement polariser par un réactif chargé qui approche ?",
        molecules=[link("benzene"), link("naphtalene")],
        problematique="Un réactif chargé qui approche modifie l'électronégativité effective de l'atome visé ; la réponse de la densité π dépend du site.",
        hypotheses=["π_μμ = ∂q_μ/∂h_μ ≥ 0 : variation de densité de l'atome quand son propre α change.", "Grande π_μμ : densité facile à déplacer, site plus réactif (pour un même type d'atome)."],
        questions=["Relever π_μμ du benzène (référence).", "Relever π_μμ pour les positions α, β et de jonction du naphtalène. Classer.", "Comparer au classement par f⁻ ou L⁺."],
        mise_en_oeuvre=["Panneau 5 : colonne π_μμ.", "En ligne de commande : " + cli("naphtalene")],
        tableau={"entetes": ["molécule", "position", "π_μμ (1/|β|)"],
                 "lignes": [["benzène", "C1", n(bz.pol_self[0])], ["naphtalène", "C1 (α)", n(np_.pol_self[0])], ["naphtalène", "C2 (β)", n(np_.pol_self[1])],
                            ["naphtalène", "C4a (jonction)", n(np_.pol_self[8])]]},
        analyse=[f"Naphtalène : π(α) = {n(np_.pol_self[0])} > π(β) = {n(np_.pol_self[1])} > benzène {n(bz.pol_self[0])} > jonction {n(np_.pol_self[8])} : même classement que f⁻, L⁺ et F.",
                 "Indice utile pour comparer des sites de même nature ; il ne dit rien du sens de la réaction (électrophile ou nucléophile)."]))

    pb = lambda k: [R(k).pol_bond[b][b] for b in range(len(R(k).bonds))]
    p20 = R("polyene20")
    S.append(dict(
        key="polarisabilite-liaison", cat="locale", titre="Polarisabilité de liaison : alternance des annulènes et du polyacétylène",
        resume="Pourquoi les grands annulènes et le polyacétylène alternent-ils leurs liaisons ?",
        molecules=[link("benzene"), link("annulene18"), link("annulene16"), link("polyene20")],
        problematique="Le benzène a six liaisons égales ; le polyacétylène dimérise (≈ 1,36 et 1,44 Å) et les [4n]annulènes alternent fortement. Le [18]annulène alterne peu.",
        hypotheses=["Polarisabilité de liaison π_μν,μν = ∂p_μν/∂β_μν (en 1/|β|) : réponse de l'ordre de liaison à un raccourcissement (β plus grand).",
                    "Si elle est grande, raccourcir une liaison sur deux renforce l'ordre de ces liaisons et abaisse l'énergie π plus que ne coûte la déformation σ : la structure à liaisons égales devient instable (Longuet-Higgins et Salem ; instabilité de Peierls dans le solide)."],
        questions=["Relever π_μν,μν pour le benzène, le [18]annulène, et les liaisons centrales du polyène C₂₀.",
                   "Pourquoi n'est-elle pas calculée pour le [16]annulène ? Que signifie un écart HO–BV nul ?",
                   "Relier la tendance à la taille du système et à l'écart HO–BV."],
        mise_en_oeuvre=["Panneau 5 : tableau par liaison, colonne π_μν,μν ; « multiplicité » et « écart HO–BV ».", "En ligne de commande : " + cli("polyene20", " --csv c20")],
        tableau={"entetes": ["système", "écart HO–BV (|β|)", "π_μν,μν (1/|β|)"],
                 "lignes": [["benzène", n(bz.gap), n(pb("benzene")[0])], ["[18]annulène", n(R("annulene18").gap), n(pb("annulene18")[0])],
                            ["C₂₀H₂₂, liaisons centrales (simple / double)", n(p20.gap), f"{n(pb('polyene20')[9])} / {n(pb('polyene20')[8])}"],
                            ["[16]annulène", n(R("annulene16").gap), "diverge (couche ouverte)"]]},
        analyse=[f"La polarisabilité croît quand l'écart diminue : benzène {n(pb('benzene')[0])}, [18]annulène {n(pb('annulene18')[0])}, liaisons centrales de C₂₀ jusqu'à {n(max(pb('polyene20')))}.",
                 "Pour le [16]annulène (4n), HO et BV sont dégénérées (écart nul) : la polarisabilité diverge, la structure symétrique est instable et les liaisons alternent fortement (effet Jahn–Teller du pseudo-ordre 2).",
                 "Pour une chaîne infinie, l'écart tend vers 0 et la polarisabilité diverge : dimérisation de Peierls du polyacétylène, qui ouvre un écart d'environ 1,5 eV.",
                 "Le [18]annulène (4n + 2) garde un écart fini : il alterne peu, mais plus que le benzène."]))

    # ================================================================ 4. globale
    S.append(dict(
        key="durete-acenes", cat="globale", titre="Dureté et mollesse des acènes",
        resume="Comment la réactivité globale évolue-t-elle quand la molécule grandit ?",
        molecules=[link(k) for k in ac],
        problematique="Les grands acènes sont de plus en plus réactifs. La DFT conceptuelle propose des indices globaux pour le quantifier.",
        hypotheses=["Koopmans : IP = −ε_HO, EA = −ε_BV. Dureté η = (IP − EA)/2 = (x_HO − x_BV)|β|/2 ; mollesse S = 1/(2η).",
                    "Principe de dureté maximale (Pearson) : à potentiel chimique fixé, un système tend vers la dureté maximale ; une molécule molle est réactive."],
        questions=["Calculer η et S pour les cinq acènes.", "Comment varient-ils ? Relier au principe de dureté maximale.", "Pourquoi η ne dépend-il pas de α ?"],
        mise_en_oeuvre=["Panneau 5 : « η dureté » et « S mollesse ».", "En ligne de commande : " + cli("acene3")],
        tableau={"entetes": ["acène", "η (|β|)", "S (1/|β|)"],
                 "lignes": [[MOL[k]["titre"], n(R(k).global_reactivity["eta"]), n(R(k).global_reactivity["S"])] for k in ac]},
        analyse=[f"η diminue ({', '.join(n(R(k).global_reactivity['eta'], 2) for k in ac)} |β|) et S augmente : les acènes deviennent mous, donc réactifs, en accord avec l'expérience.",
                 "α s'élimine dans IP − EA : η et S sont les descripteurs globaux les plus robustes du modèle."]))

    al = {"alpha_eV": -6.6, "beta_eV": -2.7}
    ac_, bu_ = R("acroleine", **al), R("butadiene", **al)
    S.append(dict(
        key="electrophilie-michael", cat="globale", titre="Électrophilie : accepteur de Michael contre diène",
        resume="L'acroléine est-elle plus électrophile que le butadiène ?",
        molecules=[link("acroleine"), link("butadiene")],
        problematique="Les composés carbonylés α,β-insaturés acceptent les nucléophiles (addition de Michael), contrairement aux diènes.",
        hypotheses=["Une BV basse en énergie (x_BV le moins négatif) signale un bon accepteur d'électrons.",
                    "Électrophilie de Parr ω = μ²/(2η) : dépend de α ; on prend ici α = −6,6 eV et β = −2,7 eV (même jeu pour les deux molécules)."],
        questions=["Relever x_BV pour l'acroléine et le butadiène. Laquelle a la BV la plus basse ?", "Calculer ω avec α = −6,6 eV et β = −2,7 eV.",
                   "Sur quel carbone de l'acroléine un nucléophile s'additionne-t-il (f⁺) ?"],
        mise_en_oeuvre=["Panneau 5 : régler α = −6,6 et β = −2,7, lire ω ; colonne f⁺.", "En ligne de commande : " + cli("acroleine", " --alpha -6.6 --beta -2.7")],
        tableau={"entetes": ["molécule", "x_BV", "ε_BV (eV)", "η (eV)", "ω (eV)"],
                 "lignes": [[MOL[k]["titre"], n(r.orbital_energies[r.lumo]), n(-6.6 - 2.7 * r.orbital_energies[r.lumo], 2), n(r.global_reactivity["eta"], 2), n(r.global_reactivity["omega"], 2)]
                            for k, r in (("acroleine", ac_), ("butadiene", bu_))]},
        analyse=[f"x_BV = {n(ac_.orbital_energies[ac_.lumo])} (acroléine) contre {n(bu_.orbital_energies[bu_.lumo])} (butadiène) : la BV de l'acroléine est plus basse, ω est plus grand ({n(ac_.global_reactivity['omega'], 2)} contre {n(bu_.global_reactivity['omega'], 2)} eV).",
                 f"f⁺ est maximal sur C1 ({n(ac_.f_plus[0], 2)}), le carbone β terminal : addition 1,4 (Michael) sous contrôle orbitalaire, alors que la charge favorise C3 (attaque 1,2 des nucléophiles durs).",
                 "ω dépend de α : ne comparer que des molécules calculées avec les mêmes paramètres."]))

    # ================================================================ 5. radicaux
    bzl = R("benzyle")
    S.append(dict(
        key="rpe-benzyle", cat="radicaux", titre="Densité de spin du radical benzyle (RPE)",
        resume="Interpréter le spectre RPE du radical benzyle avec la relation de McConnell.",
        molecules=[link("benzyle")],
        problematique="Le spectre RPE du radical benzyle montre des couplages hyperfins de ≈ 1,6 mT (CH₂), ≈ 0,5–0,6 mT (ortho, para) et un petit couplage méta (≈ 0,2 mT).",
        hypotheses=["L'électron célibataire occupe l'OM non liante (x = 0, SOMO) : ρ_μ = c²_μ,SOMO.",
                    "Relation de McConnell : a_H = Q ρ_C, |Q| ≈ 2,3 mT."],
        questions=["Relever les coefficients de la SOMO et les densités de spin.", "Calculer a_H pour chaque position.",
                   "Vérifier la règle des coefficients de l'OM non liante : somme des coefficients des voisins d'un atome non étoilé = 0."],
        mise_en_oeuvre=["Panneau 5 (radical : colonnes ρ_spin et a_H) ; panneau 2, OM n°4 (non liante).", "En ligne de commande : " + cli("benzyle")],
        tableau={"entetes": ["position", "ρ", "a_H calc. (mT)", "a_H exp. (mT, ordre de grandeur)"],
                 "lignes": [[lab("benzyle", m), n(bzl.spin_density[m]), n(abs(bzl.hyperfine_McConnell[m]), 2) if bzl.hyperfine_McConnell[m] is not None else "—", e]
                            for m, e in ((6, "1,63"), (1, "0,51"), (2, "0,18"), (3, "0,62"))]},
        analyse=[f"ρ(CH₂) = 4/7 = {n(bzl.spin_density[6])}, ρ(ortho) = ρ(para) = 1/7 = {n(bzl.spin_density[1])}, ρ(méta) = 0 : la SOMO n'a de coefficients que sur les atomes « étoilés ».",
                 "Ordres de grandeur corrects pour CH₂, ortho et para. Le couplage méta observé vient de la polarisation de spin (densité négative), absente d'un modèle à un électron : limite de Hückel.",
                 "Les valeurs expérimentales citées sont des ordres de grandeur de la littérature."]))

    na = R("naphtalene_anion", mcconnell_Q_mT=-2.7)
    S.append(dict(
        key="rpe-naphtalene", cat="radicaux", titre="Radical anion du naphtalène : test de McConnell",
        resume="Prévoir les constantes de couplage hyperfin du radical anion du naphtalène.",
        molecules=[link("naphtalene_anion")],
        problematique="Le naphtalène réduit par le sodium donne un radical anion vert dont le spectre RPE présente deux couplages : 0,495 mT (4 H α) et 0,183 mT (4 H β).",
        hypotheses=["L'électron ajouté occupe la BV du naphtalène neutre : ρ_μ = c²_μ,BV.", "a_H = Q ρ_C avec |Q| ≈ 2,7 mT (valeur adaptée aux radicaux anions)."],
        questions=["Charger le naphtalène avec la charge −1 ; relever les densités de spin en α et β.", "Calculer a_H avec Q = −2,7 mT ; comparer à l'expérience.",
                   "Combien de raies attend-on dans le spectre (deux groupes de 4 protons équivalents) ?"],
        mise_en_oeuvre=["Charger la molécule (charge −1 déjà réglée) ; panneau 5 : régler Q = −2,7 mT, colonnes ρ_spin et a_H.",
                        "En ligne de commande : " + cli("naphtalene_anion") + " (paramètre mcconnell_Q_mT = −2,7 dans un fichier --params)"],
        tableau={"entetes": ["position", "ρ", "a_H calc. (mT)", "a_H exp. (mT)"],
                 "lignes": [["C1 (α)", n(na.spin_density[0]), n(abs(na.hyperfine_McConnell[0]), 3), "0,495"], ["C2 (β)", n(na.spin_density[1]), n(abs(na.hyperfine_McConnell[1]), 3), "0,183"]]},
        analyse=[f"ρ(α) = {n(na.spin_density[0])}, ρ(β) = {n(na.spin_density[1])} ; avec |Q| = 2,7 mT : a_H(α) = {n(abs(na.hyperfine_McConnell[0]), 2)} mT et a_H(β) = {n(abs(na.hyperfine_McConnell[1]), 2)} mT, très proches de l'expérience.",
                 "Spectre : 5 × 5 = 25 raies (deux quintuplets imbriqués). C'est le test canonique de la relation de McConnell."]))

    # ================================================================ 6. topologie
    rk = ["c3h3p", "cyclobutadiene", "c5h5m", "c5h5p", "benzene", "c7h7p", "cot"]
    S.append(dict(
        key="regle-4n2", cat="topologie", titre="Règle 4n + 2 et couche fermée : petits cycles",
        resume="Quels cycles conjugués sont aromatiques, lesquels sont antiaromatiques ?",
        molecules=[link(k) for k in rk],
        problematique="Le cation tropylium et l'anion cyclopentadiényle sont des espèces stables ; le cyclobutadiène est très réactif, le cyclooctatétraène n'est pas plan (forme en baignoire).",
        hypotheses=["Cycle à N atomes : x_k = 2 cos(2πk/N) ; niveaux par paires dégénérées au-dessus du niveau le plus bas (cercle de Frost).",
                    "4n + 2 électrons π : toutes les paires sont pleines (couche fermée) ; 4n : une paire dégénérée à moitié pleine (diradical, triplet en Hückel)."],
        questions=["Pour chaque cycle, relever les niveaux, les occupations et la multiplicité.", "Lesquels ont une couche fermée ? Vérifier la règle 4n + 2.",
                   "Le cyclooctatétraène plan a une DE positive. Pourquoi ne suffit-elle pas à le rendre aromatique ?"],
        mise_en_oeuvre=["Panneau 2 : diagramme (flèches : électrons) ; panneau 5 : « règle de Hückel », « multiplicité », DE.", "En ligne de commande : " + cli("cot")],
        tableau={"entetes": ["espèce", "N_π", "niveaux x (occupation)", "couche", "DE (|β|)"],
                 "lignes": [[MOL[k]["titre"], str(R(k).n_pi),
                             " ; ".join(f"{n(x, 2)}{f' ({n(o, 0)})' if o else ''}" for x, o in zip(R(k).orbital_energies, R(k).occupations)),
                             "fermée" if R(k).closed_shell else f"ouverte (triplet)" if R(k).multiplicity == 3 else "ouverte", n(R(k).DE)] for k in rk]},
        analyse=["C₃H₃⁺ (2 e⁻), C₅H₅⁻, C₆H₆, C₇H₇⁺ (6 e⁻) : couche fermée, aromatiques.",
                 "C₄H₄, C₅H₅⁺ (4 e⁻) et C₈H₈ plan (8 e⁻) : deux électrons dans une paire dégénérée (triplet en Hückel) ; la molécule se déforme pour lever la dégénérescence (Jahn–Teller) : "
                 "rectangle pour C₄H₄, baignoire pour C₈H₈.",
                 f"La DE du C₈H₈ plan ({n(R('cot').DE)} |β|) est positive : DE seule ne détecte pas l'antiaromaticité, il faut regarder la couche ouverte (ou la REPE)."]))

    c6 = R("c60")
    degs = [(x, g) for x, g in c6.degeneracies]
    ih = c6.homo
    S.append(dict(
        key="c60", cat="topologie", titre="Dégénérescences du fullerène C₆₀",
        resume="Pourquoi C₆₀ accepte-t-il jusqu'à six électrons ?",
        molecules=[link("c60", "fullerène C₆₀ (ligne de commande ; dessin 2D peu lisible)")],
        problematique="C₆₀ se réduit réversiblement jusqu'à C₆₀⁶⁻ ; K₃C₆₀ est supraconducteur (≈ 19 K).",
        hypotheses=["Approximation de Hückel sur la sphère : une orbitale p radiale par atome, mêmes β pour les 90 liaisons (on néglige la différence entre liaisons 6-6 et 5-6).",
                    "Haute symétrie (I_h) : niveaux fortement dégénérés (jusqu'à 9)."],
        questions=["Relever x et la dégénérescence de la HO et de la BV.", "Combien d'électrons la BV peut-elle recevoir ?", "Calculer l'écart HO–BV et le nombre de structures de Kekulé."],
        mise_en_oeuvre=["En ligne de commande (le calcul prend une trentaine de secondes) : " + cli("c60", " --out c60.json"),
                        "Lire « dégénérescences » et « écart HO–BV » dans le tableau des descripteurs globaux."],
        tableau={"entetes": ["niveau", "x", "dégénérescence"],
                 "lignes": [["HO", n(c6.orbital_energies[ih]), str(len([1 for x in c6.orbital_energies if abs(x - c6.orbital_energies[ih]) < 1e-5]))],
                            ["BV", n(c6.orbital_energies[c6.lumo]), str(len([1 for x in c6.orbital_energies if abs(x - c6.orbital_energies[c6.lumo]) < 1e-5]))],
                            ["écart HO–BV", n(c6.gap), "—"], ["structures de Kekulé", str(c6.n_kekule), "—"]]},
        analyse=[f"HO à x = {n(c6.orbital_energies[ih])} (5 fois dégénérée, pleine : 10 e⁻), BV à x = {n(c6.orbital_energies[c6.lumo])} (3 fois dégénérée, vide), écart {n(c6.gap, 2)} |β|.",
                 "La BV triple, basse en énergie (x ≈ 0, presque non liante), peut recevoir 6 électrons : C₆₀⁶⁻. À moitié pleine (3 e⁻), elle donne la bande de conduction de K₃C₆₀.",
                 f"K = {c6.n_kekule} structures de Kekulé (valeur connue : 12 500)."]))

    kk = ["benzene", "naphtalene", "anthracene", "phenanthrene", "triangulene"]
    S.append(dict(
        key="kekule", cat="topologie", titre="Nombre de structures de Kekulé",
        resume="Le nombre de structures de résonance prédit-il la stabilité des benzénoïdes ?",
        molecules=[link(k) for k in kk],
        problematique="Chimistes et graphistes comptent les structures de Kekulé : plus il y en a, plus la molécule serait stabilisée par résonance.",
        hypotheses=["K = nombre de couplages parfaits du graphe (façons de placer N/2 doubles liaisons sur tous les atomes).",
                    "Pour les benzénoïdes, ln K est corrélé à l'énergie de résonance."],
        questions=["Dénombrer à la main les structures de Kekulé du naphtalène, puis vérifier.", "Comparer K et DE pour l'anthracène et le phénanthrène.",
                   "Le triangulène a K = 0 : que cela signifie-t-il ? Relever sa multiplicité."],
        mise_en_oeuvre=["Panneau 5 : « structures de Kekulé », DE, « multiplicité ».", "En ligne de commande : " + cli("triangulene")],
        tableau={"entetes": ["molécule", "K", "DE (|β|)", "multiplicité"],
                 "lignes": [[MOL[k]["titre"], str(R(k).n_kekule), n(R(k).DE) if R(k).n_kekule else "—", str(R(k).multiplicity)] for k in kk]},
        analyse=[f"K = {', '.join(str(R(k).n_kekule) for k in kk[:4])} pour le benzène, le naphtalène, l'anthracène et le phénanthrène ; "
                 f"phénanthrène (K = 5) plus stable que l'anthracène (K = 4), comme DE ({n(R('phenanthrene').DE)} contre {n(R('anthracene').DE)}).",
                 f"Triangulène : K = 0, aucune structure à couche fermée ; Hückel donne deux OM non liantes à moitié pleines (multiplicité {R('triangulene').multiplicity}) : "
                 "diradical non kékuléen, synthétisé seulement en 2017 sur surface."]))

    gk = ["naphtalene", "anthracene", "phenanthrene"]
    S.append(dict(
        key="energie-graphe", cat="topologie", titre="Énergie de graphe et polynôme caractéristique",
        resume="Peut-on estimer E_π sans diagonaliser ?",
        molecules=[link(k) for k in gk],
        problematique="Pour un hydrocarbure, la matrice de Hückel est la matrice d'adjacence du graphe : toute l'information est topologique.",
        hypotheses=["Énergie de graphe E_G = Σ |x_i| (Gutman). Pour un alternant neutre à couche fermée, la moitié des x_i sont positifs et occupés deux fois : E_G = E_π (en |β|).",
                    "Théorème de Sachs : les coefficients du polynôme caractéristique se lisent sur le graphe (coefficient de x^(N−2) = −nombre de liaisons)."],
        questions=["Relever E_π et E_G pour le naphtalène, l'anthracène, le phénanthrène. Vérifier l'égalité.",
                   "Relever le polynôme caractéristique du naphtalène ; vérifier que le coefficient de x⁸ vaut −11.", "Classer les deux isomères C₁₄H₁₀ par E_G."],
        mise_en_oeuvre=["Panneau 5 : « énergie de graphe », « polynôme caractéristique ».", "En ligne de commande : " + cli("naphtalene")],
        tableau={"entetes": ["molécule", "E_π (β)", "E_G", "liaisons"],
                 "lignes": [[MOL[k]["titre"], n(R(k).E_pi), n(R(k).graph_energy), str(len(R(k).bonds))] for k in gk]},
        analyse=[f"E_G = E_π pour les trois alternants ({', '.join(n(R(k).graph_energy, 2) for k in gk)}).",
                 f"Phénanthrène ({n(R('phenanthrene').graph_energy, 2)}) > anthracène ({n(R('anthracene').graph_energy, 2)}) : le classement des isomères ne demande que le graphe.",
                 "Polynôme du naphtalène : " + H._poly_str(R("naphtalene").char_poly) + "."]))

    pk = ["n_pentane", "isopentane", "neopentane"]
    S.append(dict(
        key="indices-topologiques", cat="topologie", titre="Indices de Hosoya et de Randić : isomères du pentane",
        resume="Relier un nombre calculé sur le graphe à une propriété physique.",
        molecules=[link(k) for k in pk],
        problematique="Les trois isomères C₅H₁₂ bouent à 36, 28 et 9,5 °C : plus la molécule est ramifiée, plus elle est compacte et volatile. Un indice topologique peut-il ordonner ces valeurs ?",
        hypotheses=["Graphe du squelette carboné (sans H) ; aucune hypothèse électronique : ici, seule la topologie est utilisée (le « système π » n'a pas de sens chimique pour un alcane).",
                    "Indice de Hosoya Z : nombre de couplages ; indice de Randić χ = Σ (d_i d_j)^(−1/2)."],
        questions=["Calculer Z et χ pour les trois isomères (à la main pour Z, puis vérifier).", "Tracer la température d'ébullition en fonction de χ.", "Quelle est la limite de cette approche ?"],
        mise_en_oeuvre=["Panneau 5 : « indice de Hosoya Z » et « indice de Randić » (ignorer les autres descripteurs, sans objet ici).", "En ligne de commande : " + cli("isopentane")],
        tableau={"entetes": ["isomère", "Z", "χ (Randić)", "T_éb (°C)"],
                 "lignes": [[MOL[k]["titre"], str(R(k).hosoya_index), n(R(k).randic_index), t] for k, t in zip(pk, ("36", "28", "9,5"))]},
        analyse=[f"Z = {', '.join(str(R(k).hosoya_index) for k in pk)} et χ = {', '.join(n(R(k).randic_index) for k in pk)} : les deux indices baissent avec la ramification, comme la température d'ébullition.",
                 "Corrélation qualitative sur une famille d'isomères ; elle ne remplace pas un modèle des interactions intermoléculaires (relations quantitatives structure-propriété, QSPR)."]))
    return S


def main():
    subj = subjects()
    keys = sorted({m["mol"] for s in subj for m in s["molecules"]})
    mols = {}
    for k in keys:
        d = dict(MOL[k])
        if k == "c60":
            d["page"] = False                      # dessin 2D illisible : ligne de commande seulement
        mols[k] = d
    data = {"categories": [{"key": k, "titre": t, "resume": r} for k, t, r in CATS], "sujets": subj,
            "note": ("Valeurs calculées par scripts/huckel.py (Hückel simple, paramètres de Streitwieser). Les valeurs expérimentales "
                     "citées sont des ordres de grandeur de la littérature, à vérifier dans une source de référence avant un usage en examen.")}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "sujets.json").write_text(json.dumps(data, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    (OUT / "molecules_sujets.json").write_text(json.dumps(mols, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"{len(subj)} sujets, {len(mols)} molécules → {OUT / 'sujets.json'}, {OUT / 'molecules_sujets.json'}")


if __name__ == "__main__":
    main()

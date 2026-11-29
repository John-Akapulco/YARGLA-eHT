"""Compare les résultats des calculs des fiches TP aux valeurs des corrigés « Pour l'enseignant ».

Usage : python check_tp.py DOSSIER_EXEMPLES
DOSSIER_EXEMPLES est la copie de examples/ où run_tp.sh a lancé les calculs des fiches.
Code de sortie 1 si une valeur s'écarte du corrigé.
"""
import json, os, subprocess, sys
import numpy as np

EX = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else sys.exit(__doc__)
PY = sys.executable
B2C = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "bind2csv.py")
trapz = getattr(np, "trapezoid", None) or np.trapz
nok = nko = 0


def chk(label, got, want, tol):
    global nok, nko
    ok = abs(got - want) <= tol
    nok += ok; nko += not ok
    print(f"  [{'ok' if ok else 'ÉCART'}] {label:58s} calcul {got:+10.3f}   fiche {want:+10.3f}")


def chk_txt(label, got, want):
    global nok, nko
    ok = got == want
    nok += ok; nko += not ok
    print(f"  [{'ok' if ok else 'ÉCART'}] {label:58s} calcul {got!s:>10}   fiche {want!s:>10}")


def page(path):
    s = open(path).read()
    return json.JSONDecoder().raw_decode(s[s.index("const DATA = ") + 13:])[0]


def summary(d, name):
    return json.load(open(os.path.join(d, f"{name}_summary.json")))


def curve(sm, name):
    return next(c for c in sm["curves"] if c["name"] == name)


def tick_idx(D, label):
    """Indices des points k du chemin à l'abscisse d'une étiquette."""
    x = np.array(D["bands"]["x"])
    out = []
    for t in D["bands"]["ticks"]:
        if label in t["label"].split("|"):
            out += list(np.where(np.abs(x - t["x"]) < 1e-4)[0])
    return out


def dos_at_EF(d, bindfile, sigma):
    """DOS totale à E_F, recalculée par bind2csv avec un autre σ."""
    subprocess.run([PY, B2C, bindfile, "--sigma", str(sigma), "--fermi-zero", "--no-plot", "--prefix", "chk"],
                   cwd=d, check=True, capture_output=True)
    a = np.genfromtxt(os.path.join(d, "chk_dos.csv"), delimiter=",", names=True)
    return float(np.interp(0.0, a["E"], a["DOS_total"]))


def band_edges(D, nocc):
    E = np.array(D["bands"]["E"]) - D["fermi"]
    vb, cb = E[:, nocc - 1], E[:, nocc]
    return E, int(vb.argmax()), int(cb.argmin()), cb.min() - vb.max()


def label_of(D, i):
    x = D["bands"]["x"][i]
    for t in D["bands"]["ticks"]:
        if abs(t["x"] - x) < 1e-4:
            return t["label"]
    return "k=" + str(D["bands"]["k"][i])


# ------------------------------------------------------------------ TP 1
print("TP 1 : chaîne H")
d = os.path.join(EX, "01_chaine_H")
for f, s in (("H_chaine.bind", 0.1), ("H_chaine_2A.bind", 0.3)):
    subprocess.run([PY, B2C, f, "--sigma", str(s), "--fermi-zero", "--no-plot"], cwd=d, check=True,
                   capture_output=True)
D = page(os.path.join(d, "H_chaine_view.html"))
chk("1 Å : E_F (eV)", D["fermi"], -11.04, 0.01)
E = np.array(D["bands"]["E"])[:, 0]
iG, iX = tick_idx(D, "Γ")[0], tick_idx(D, "X")[0]
chk("1 Å : bande en Γ (eV)", E[iG], -19.12, 0.01)
chk("1 Å : bande en X (eV)", E[iX], 18.99, 0.01)
chk("1 Å : largeur de bande (eV)", E[iX] - E[iG], 38.0, 0.2)
chk("1 Å : stabilisation sous H_ii = −13,6 (eV)", -13.6 - E[iG], 5.5, 0.05)
chk("1 Å : déstabilisation au-dessus de H_ii (eV)", E[iX] + 13.6, 32.6, 0.05)
# coefficients aux points k : galerie
ko = D["korb"]
print("     galerie : points k", [p.get("label") for p in ko["points"]] if isinstance(ko, dict) and "points" in ko
      else (list(ko.keys()) if isinstance(ko, dict) else len(ko)))
sm = summary(d, "H_chaine")
c1 = [c for c in sm["curves"] if c["name"].startswith("COOP")]
for c in c1:
    print("     courbe", c["name"], "moyenne bind", c["bind_average"])
chk("1 Å : COOP 1ers voisins intégré à E_F", c1[0]["bind_average"], 0.347, 0.001)
chk("1 Å : COOP 2es voisins intégré à E_F", c1[1]["bind_average"], -0.031, 0.001)
a = np.genfromtxt(os.path.join(d, "H_chaine_coop.csv"), delimiter=",", names=True)
n1, n2 = c1[0]["name"], c1[1]["name"]
y1, y2, e = a[n1], a[n2], a["E"]
chk("1 Å : COOP 1ers voisins, maximum (vers −8 eV)", y1.max(), 0.29, 0.01)
chk("1 Å :   position de ce maximum (eV, / E_F)", e[y1.argmax()], -8, 1.0)
chk("1 Å : COOP 1ers voisins à E_F", float(np.interp(0, e, y1)), 0.0, 0.01)
chk("1 Å : COOP 1ers voisins, minimum (vers +30 eV)", y1.min(), -0.72, 0.01)
chk("1 Å :   position de ce minimum (eV, / E_F)", e[y1.argmin()], 30, 1.0)
band = (e > E[iG] - D["fermi"] - 0.3) & (e < E[iX] - D["fermi"] + 0.3)
lo = e < (E[iG] - D["fermi"] + 3)
hi = e > (E[iX] - D["fermi"] - 3)
chk("1 Å : COOP 2es voisins en bas de bande (max)", y2[lo].max(), 0.06, 0.01)
chk("1 Å : COOP 2es voisins à E_F", float(np.interp(0, e, y2)), -0.01, 0.01)
chk("1 Å : COOP 2es voisins en haut de bande (max)", y2[hi].max(), 0.16, 0.01)
D2 = page(os.path.join(d, "H_chaine_2A_view.html"))
chk("2 Å : E_F (eV)", D2["fermi"], -13.55, 0.01)
E2 = np.array(D2["bands"]["E"])[:, 0]
print(f"     2 Å : bande de {E2.min():.2f} à {E2.max():.2f} eV (largeur {E2.max()-E2.min():.2f}, "
      f"−{-13.6-E2.min():.2f} / +{E2.max()+13.6:.2f} autour de H_ii)")

# ------------------------------------------------------------------ TP 2
print("TP 2 : fluor cubique")
d = os.path.join(EX, "02_fluor_cubique", "F_cubique_eht")
D = page(os.path.join(d, "F_cubique_view.html"))
chk("E_F (eV)", D["fermi"], -16.51, 0.01)
E = np.array(D["bands"]["E"]) - D["fermi"]
fat = np.array(D["bands"]["fat"])          # [k][bande][groupe]
G = D["groups"]
ref = {"Γ": (-28.73, {"F-px": -0.22, "F-py": -0.22, "F-pz": -0.22}),
       "X": (-24.92, {"F-py": -3.62, "F-px": 0.17, "F-pz": 0.17}),
       "M": (-21.32, {"F-px": -2.95, "F-py": -2.95, "F-pz": 0.53}),
       "R": (-17.91, {"F-px": -2.36, "F-py": -2.36, "F-pz": -2.36})}
for lab, (es, ep) in ref.items():
    i = tick_idx(D, lab)[0]
    chk(f"{lab} {tuple(D['bands']['k'][i])} : bande s", E[i, 0], es, 0.01)
    degenerate = len(set(ep.values())) == 1
    for g, v in ep.items():
        if degenerate:
            chk(f"{lab} : bandes p (dégénérées)", E[i, 1:].mean(), v, 0.01)
            chk(f"{lab} :   écart entre les 3 bandes p", np.ptp(E[i, 1:]), 0.0, 0.01)
            break
        b = 1 + int(fat[i, 1:, G.index(g)].argmax())      # bande où cette orbitale pèse le plus
        chk(f"{lab} : bande à caractère {g} (poids {fat[i, b, G.index(g)]:.2f})", E[i, b], v, 0.01)
Es = E[:, 0]
chk_txt("bande s : minimum en", label_of(D, int(Es.argmin())), "Γ")
chk_txt("bande s : maximum en", label_of(D, int(Es.argmax())), "R")
sm = summary(d, "F_cubique")
chk("PDOS s jusqu'à E_F", curve(sm, "PDOS_F-s")["integral_to_EF"], 2.00, 0.005)
for o in "xyz":
    chk(f"PDOS p{o} jusqu'à E_F", curve(sm, f"PDOS_F-p{o}")["integral_to_EF"], 1.67, 0.005)
chk("PDOS p total", sum(curve(sm, f"PDOS_F-p{o}")["integral_to_EF"] for o in "xyz"), 5.00, 0.005)
chk("électrons (DOS intégrée)", sm["electrons_from_DOS"], 7.0, 0.005)
cp = [c for c in sm["curves"] if c["name"].startswith("COOP")]
chk("COOP F–F : distance (Å)", cp[0]["d_A"], 2.0, 0.001)
chk("COOP F–F intégré à E_F", cp[0]["bind_average"], 0.013, 0.0005)

# ------------------------------------------------------------------ TP 3
print("TP 3 : diamant")
d = os.path.join(EX, "03_diamant", "diamant_eht")
D = page(os.path.join(d, "diamant_view.html"))
sm = summary(d, "diamant")
chk("E_F (eV)", D["fermi"], -9.3566, 0.0001)
E, iv, ic, gap = band_edges(D, 4)
chk("gap (eV)", gap, 4.97, 0.005)
chk_txt("haut de valence en", label_of(D, iv), "Γ")
chk_txt("bas de conduction en", label_of(D, ic), "Γ")
chk("DOS intégrée à E_F", sm["electrons_from_DOS"], 8.00, 0.005)
a = np.genfromtxt(os.path.join(d, "diamant_dos.csv"), delimiter=",", names=True)
chk("DOS intégrée sur toutes les bandes", float(trapz(a["DOS_total"], a["E"])), 16.0, 0.05)
chk("PDOS s à E_F", curve(sm, "PDOS_C-s")["integral_to_EF"], 2.29, 0.005)
chk("PDOS p à E_F", curve(sm, "PDOS_C-p")["integral_to_EF"], 5.71, 0.005)
c = curve(sm, "COOP_C-C_1.545")
chk("COOP C–C : distance (Å)", c["d_A"], 1.545, 0.001)
chk("COOP C–C intégré à E_F", c["bind_average"], 0.785, 0.0005)
chk("−HP C–C intégré à E_F (eV)", -curve(sm, "mHP_C-C_1.545")["bind_average"], 20.4, 0.05)
a = np.genfromtxt(os.path.join(d, "diamant_coop.csv"), delimiter=",", names=True)
vb = (a["E"] > E[:, 0].min() + 0.5) & (a["E"] < -0.5)
cb = (a["E"] > gap + 0.5) & (a["E"] < E[:, 7].max() - 0.5)
print(f"     COOP C–C : min dans la valence {a['COOP_CC_1545'][vb].min():+.4f}, "
      f"max dans la conduction {a['COOP_CC_1545'][cb].max():+.4f}")

# ------------------------------------------------------------------ TP 4
print("TP 4 : sodium")
for name, ef, width, s_, p_, coop in (("Na_cc", -4.733, 4.83, 0.79, 0.22, 0.093),
                                      ("Na_std", -4.759, 10.55, 0.67, 0.34, 0.163)):
    tag = "ajustés" if name == "Na_cc" else "standard"
    d = os.path.join(EX, "04_sodium", name + "_eht")
    D = page(os.path.join(d, name + "_view.html"))
    sm = summary(d, name)
    chk(f"[{tag}] E_F (eV)", D["fermi"], ef, 0.001)
    E1 = np.array(D["bands"]["E"])[:, 0]
    chk(f"[{tag}] largeur de la bande la plus basse (eV)", E1.max() - E1.min(), width, 0.01)
    if name == "Na_cc":
        chk_txt(f"[{tag}] minimum en", label_of(D, int(E1.argmin())), "Γ")
        chk_txt(f"[{tag}] maximum en", label_of(D, int(E1.argmax())).split("|")[0], "P")
        chk(f"[{tag}] DOS(E_F), σ = 0,05 eV", dos_at_EF(d, name + ".bind", 0.05), 0.44, 0.01)
        chk(f"[{tag}] électrons", sm["electrons_from_DOS"], 1.01, 0.005)
    chk(f"[{tag}] PDOS 3s à E_F", curve(sm, "PDOS_Na-s")["integral_to_EF"], s_, 0.005)
    chk(f"[{tag}] PDOS 3p à E_F", curve(sm, "PDOS_Na-p")["integral_to_EF"], p_, 0.005)
    c = [c for c in sm["curves"] if c["name"].startswith("COOP")][0]
    chk(f"[{tag}] COOP Na–Na : distance (Å)", c["d_A"], 3.715, 0.001)
    chk(f"[{tag}] COOP Na–Na intégré", c["bind_average"], coop, 0.0005)
print(f"     COOP Na–Na : {c['nbonds_averaged']} liaisons moyennées par bind (8 voisins = 4 paires ±)")

# ------------------------------------------------------------------ TP 5
print("TP 5 : silicium")
for name, ef, gap_ref, vbm, cbm, pd in (("Si", -8.312, 1.84, "Γ", (0.317, 0, 0.317), (2.68, 5.31, 0.02)),
                                        ("Si_std", -7.381, 4.84, "Γ", "Γ", (2.27, 5.73, None))):
    tag = "ajustés" if name == "Si" else "standard"
    d = os.path.join(EX, "05_silicium", name + "_eht")
    D = page(os.path.join(d, name + "_view.html"))
    sm = summary(d, name)
    chk(f"[{tag}] E_F (eV)", D["fermi"], ef, 0.001)
    E, iv, ic, gap = band_edges(D, 4)
    chk(f"[{tag}] gap (eV)", gap, gap_ref, 0.005)
    chk_txt(f"[{tag}] haut de valence en", label_of(D, iv), vbm)
    if isinstance(cbm, tuple):
        k = D["bands"]["k"][ic]
        print(f"     [{tag}] bas de conduction : k = {k}")
        for j in range(3):
            chk(f"[{tag}] bas de conduction, k{j+1}", k[j], cbm[j], 0.002)
        # fraction de Γ–X : position sur le segment Γ–X le plus proche
        ig, ix = tick_idx(D, "Γ"), tick_idx(D, "X")
        x = np.array(D["bands"]["x"])
        seg = min(((g, h) for g in ig for h in ix), key=lambda p: abs(p[0] - p[1]) if min(p) <= ic <= max(p) else 1e9)
        chk(f"[{tag}] bas de conduction : fraction de Γ–X (%)", 100 * abs(x[ic] - x[seg[0]]) / abs(x[seg[1]] - x[seg[0]]), 63, 0.6)
        chk_txt(f"[{tag}] gap indirect", ic != iv, True)
    else:
        chk_txt(f"[{tag}] bas de conduction en", label_of(D, ic), cbm)
    for l, v in zip("spd", pd):
        if v is not None:
            chk(f"[{tag}] PDOS {l} à E_F", curve(sm, f"PDOS_Si-{l}")["integral_to_EF"], v, 0.005)
        else:
            chk_txt(f"[{tag}] pas de PDOS d", any(c["name"] == "PDOS_Si-d" for c in sm["curves"]), False)
    if name == "Si":
        c = [c for c in sm["curves"] if c["name"].startswith("COOP")][0]
        chk(f"[{tag}] COOP Si–Si : distance (Å)", c["d_A"], 2.352, 0.001)
        chk(f"[{tag}] COOP Si–Si intégré", c["bind_average"], 0.818, 0.0005)

# ------------------------------------------------------------------ TP 6
print("TP 6 : graphite")
d = os.path.join(EX, "06_graphite", "graphite_eht")
D = page(os.path.join(d, "graphite_view.html"))
sm = summary(d, "graphite")
chk("E_F (eV)", D["fermi"], -11.003, 0.001)
E = np.array(D["bands"]["E"]) - D["fermi"]
for lab in ("K", "H"):
    i = tick_idx(D, lab)[0]
    chk(f"{lab} : écart bandes 8 / 9 (eV)", E[i, 8] - E[i, 7], 0.0, 0.005)
    chk(f"{lab} : bandes 8 et 9 / E_F (eV)", E[i, 7], 0.14, 0.005)
E, iv, ic, gap = band_edges(D, 8)
chk("« gap » sur le chemin (eV)", gap, 0.0, 0.005)
chk("DOS(E_F), σ = 0,05 eV", dos_at_EF(d, "graphite.bind", 0.05), 0.11, 0.01)
for o, v in (("s", 5.00), ("px", 3.50), ("py", 3.50), ("pz", 4.00)):
    chk(f"PDOS {o} à E_F", curve(sm, f"PDOS_C-{o}")["integral_to_EF"], v, 0.005)
s_ = curve(sm, "PDOS_C-s")["integral_to_EF"]
pxy = curve(sm, "PDOS_C-px")["integral_to_EF"] + curve(sm, "PDOS_C-py")["integral_to_EF"]
chk("rapport (px + py)/s", pxy / s_, 1.40, 0.005)
c = [c for c in sm["curves"] if c["name"].startswith("COOP")][0]
chk("COOP C–C : distance (Å)", c["d_A"], 1.423, 0.001)
chk("COOP C–C intégré", c["bind_average"], 0.897, 0.0005)
i = tick_idx(D, "Γ")[0]; j = tick_idx(D, "A")[0]
Eb = np.array(D["bands"]["E"])
print(f"     dispersion max Γ–A {np.abs(Eb[j]-Eb[i])[:8].max():.2f} eV ; "
      f"largeur des bandes occupées {Eb[:, 7].max()-Eb[:, 0].min():.2f} eV")
d = os.path.join(EX, "06_graphite", "graphite_std_eht")
sm = summary(d, "graphite_std")
chk("[standard] PDOS s", curve(sm, "PDOS_C-s")["integral_to_EF"], 4.55, 0.005)
chk("[standard] PDOS px + py", curve(sm, "PDOS_C-px")["integral_to_EF"] + curve(sm, "PDOS_C-py")["integral_to_EF"], 7.45, 0.005)
chk("[standard] PDOS pz", curve(sm, "PDOS_C-pz")["integral_to_EF"], 4.00, 0.005)

print(f"\n{nok} valeurs conformes, {nko} écarts")
sys.exit(1 if nko else 0)

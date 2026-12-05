#!/usr/bin/env python3
"""Molécules des sujets d'étude Hückel simple : squelettes plans (liaisons de 1,40 Å) avec la numérotation usuelle.

Chaque molécule est un dictionnaire au format du catalogue de la page /huckel (« atomes » : x, y, type ;
« liaisons » : paires d'indices à partir de 1 ; « charge » ; « titre » ; « numerotation » : nom usuel de chaque atome).
Utilisé par scripts/huckel_sujets.py, qui écrit examples/09_huckel/sujets/molecules.json.
"""
import math
from itertools import permutations, product

B = 1.40                         # longueur des liaisons dessinées (Å), comme la page /huckel
W = B * math.sqrt(3)             # distance entre centres de deux hexagones accolés
# sommets d'un hexagone « pointe en haut » : 0 haut, 1 haut-droite, 2 bas-droite, 3 bas, 4 bas-gauche, 5 haut-gauche
HEX = [(B * math.cos(math.radians(90 - 60 * k)), B * math.sin(math.radians(90 - 60 * k))) for k in range(6)]


def _mol(title, pts, types, bonds=None, charge=0, names=None, tol=0.05):
    """Molécule depuis des points ; liaisons entre points distants de B si bonds n'est pas donné."""
    if bonds is None:
        bonds = [(i, j) for i in range(len(pts)) for j in range(i + 1, len(pts))
                 if abs(math.dist(pts[i][:2], pts[j][:2]) - B) < tol]
    atoms = []
    for (x, y, *z), t in zip(pts, types):
        a = {"x": round(x, 4), "y": round(y, 4), "type": t}
        if z:
            a["z"] = round(z[0], 4)
        atoms.append(a)
    d = {"titre": title, "charge": charge, "atomes": atoms, "liaisons": [[i + 1, j + 1] for i, j in bonds]}
    if names:
        d["numerotation"] = names
    return d


def hexes(centers, order):
    """Benzénoïde : hexagones centrés en `centers` ; `order` liste les sommets (anneau, sommet) dans l'ordre de
    numérotation voulu (sommets partagés : n'importe lequel de leurs noms)."""
    pts = {}
    for r, (cx, cy) in enumerate(centers):
        for k, (dx, dy) in enumerate(HEX):
            pts[(r, k)] = (cx + dx, cy + dy)
    out = [pts[o] for o in order]
    for i in range(len(out)):
        for j in range(i + 1, len(out)):
            assert math.dist(out[i], out[j]) > 0.5, f"sommet répété : {order[i]} et {order[j]}"
    return out


def all_hex_vertices(centers):
    seen = []
    for cx, cy in centers:
        for dx, dy in HEX:
            p = (cx + dx, cy + dy)
            if all(math.dist(p, q) > 0.5 for q in seen):
                seen.append(p)
    return seen


def polygon(n, center=(0.0, 0.0), start=90.0):
    R = B / (2 * math.sin(math.pi / n))
    return [(center[0] + R * math.cos(math.radians(start - 360 * k / n)), center[1] + R * math.sin(math.radians(start - 360 * k / n)))
            for k in range(n)]


def ring(n, title, charge=0, types=None):
    pts = polygon(n)
    return _mol(title, pts, types or ["C"] * n, [(k, (k + 1) % n) for k in range(n)], charge)


def zigzag(n, title, types=None, charge=0):
    pts = [(k * B * math.cos(math.radians(30)), (k % 2) * B * 0.5) for k in range(n)]
    return _mol(title, pts, types or ["C"] * n, [(k, k + 1) for k in range(n - 1)], charge)


def acene(n, title):
    """Acène à n cycles ; numérotation : les atomes CH d'abord (haut puis bas), puis les jonctions."""
    centers = [(k * W, 0.0) for k in range(n)]
    pts = all_hex_vertices(centers)
    return _mol(title, pts, ["C"] * len(pts))


def molecules():
    M = {}
    for n in (2, 4, 6, 8, 10):
        M[f"polyene{n}"] = zigzag(n, f"polyène linéaire C{n}H{n + 2}")
    M["benzene"] = ring(6, "benzène")
    M["cyclobutadiene"] = ring(4, "cyclobutadiène (carré)")
    M["c3h3p"] = ring(3, "cation cyclopropényle C₃H₃⁺", 1)
    M["c5h5m"] = ring(5, "anion cyclopentadiényle C₅H₅⁻", -1)
    M["c5h5p"] = ring(5, "cation cyclopentadiényle C₅H₅⁺", 1)
    M["c7h7p"] = ring(7, "cation tropylium C₇H₇⁺", 1)
    M["cot"] = ring(8, "cyclooctatétraène plan C₈H₈")
    M["annulene16"] = ring(16, "[16]annulène")
    M["annulene18"] = ring(18, "[18]annulène")
    M["polyene20"] = zigzag(20, "oligomère du polyacétylène C₂₀H₂₂")
    M["butadiene"] = zigzag(4, "butadiène (C1 à C4)")
    M["hexatriene"] = zigzag(6, "hexatriène (C1 à C6)")
    M["acroleine"] = zigzag(4, "acroléine C1=C2–C3=O4", ["C", "C", "C", "O"])
    M["pyridine"] = _mol("pyridine (N1, C2 à C6)", polygon(6), ["N"] + ["C"] * 5, [(k, (k + 1) % 6) for k in range(6)],
                         names=["N1", "C2", "C3", "C4", "C5", "C6"])
    M["pyrrole"] = _mol("pyrrole (N1, C2 à C5)", polygon(5), ["N:"] + ["C"] * 4, [(k, (k + 1) % 5) for k in range(5)],
                        names=["N1", "C2", "C3", "C4", "C5"])
    hx = polygon(6)
    M["aniline"] = _mol("aniline (C1 ipso, C2–C6, N7)", hx + [(hx[0][0], hx[0][1] + B)], ["C"] * 6 + ["N:"],
                        [(k, (k + 1) % 6) for k in range(6)] + [(0, 6)],
                        names=["C1 (ipso)", "C2 (ortho)", "C3 (méta)", "C4 (para)", "C5 (méta)", "C6 (ortho)", "N7"])
    M["benzyle"] = _mol("radical benzyle (C1 ipso, C2–C6, C7 = CH₂)", hx + [(hx[0][0], hx[0][1] + B)], ["C"] * 7,
                        [(k, (k + 1) % 6) for k in range(6)] + [(0, 6)],
                        names=["C1 (ipso)", "C2 (ortho)", "C3 (méta)", "C4 (para)", "C5 (méta)", "C6 (ortho)", "C7 (CH₂)"])
    # naphtalène : cycle droit (1) C1–C4, cycle gauche (0) C5–C8, jonctions C4a, C8a
    nap = [(1, 0), (1, 1), (1, 2), (1, 3), (0, 3), (0, 4), (0, 5), (0, 0), (1, 4), (1, 5)]
    nn = ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C4a", "C8a"]
    M["naphtalene"] = _mol("naphtalène (C1–C8, C4a, C8a)", hexes([(0, 0), (W, 0)], nap), ["C"] * 10, names=nn)
    M["naphtalene_anion"] = dict(M["naphtalene"], titre="radical anion du naphtalène C₁₀H₈•⁻", charge=-1)
    M["quinoleine"] = _mol("quinoléine (N1, C2–C8, C4a, C8a)", hexes([(0, 0), (W, 0)], nap), ["N"] + ["C"] * 9,
                           names=["N1"] + nn[1:])
    # anthracène : cycles 0 (gauche), 1 (milieu), 2 (droite)
    ant = [(2, 0), (2, 1), (2, 2), (2, 3), (0, 3), (0, 4), (0, 5), (0, 0), (1, 0), (1, 3), (2, 4), (0, 1), (1, 1), (1, 4)]
    M["anthracene"] = _mol("anthracène (C1–C10, C4a, C8a, C9a, C10a)", hexes([(0, 0), (W, 0), (2 * W, 0)], ant), ["C"] * 14,
                           names=[f"C{k}" for k in range(1, 11)] + ["C4a", "C8a", "C9a", "C10a"])
    # phénanthrène : cycle A (0, gauche), B (1, milieu), C (2, en haut à droite) ; C9–C10 : région K
    R = B
    phc = [(-W, 0), (0, 0), (W / 2, 1.5 * R)]
    phe = [(0, 3), (0, 4), (0, 5), (0, 0), (2, 5), (2, 0), (2, 1), (2, 2), (1, 2), (1, 3), (0, 1), (2, 4), (2, 3), (0, 2)]
    M["phenanthrene"] = _mol("phénanthrène (C1–C10, C4a, C4b, C8a, C10a)", hexes(phc, phe), ["C"] * 14,
                             names=[f"C{k}" for k in range(1, 11)] + ["C4a", "C4b", "C8a", "C10a"])
    for n, nm in ((1, "benzène"), (2, "naphtalène"), (3, "anthracène"), (4, "tétracène"), (5, "pentacène")):
        M[f"acene{n}"] = acene(n, nm)
    # azulène : liaison commune verticale C3a (bas) – C8a (haut) ; cycle à 5 à droite, à 7 à gauche
    p8a, p3a = (0.0, B / 2), (0.0, -B / 2)
    five = _ring_on(p8a, p3a, 5, +1)        # p8a, p3a, puis C3, C2, C1
    seven = _ring_on(p3a, p8a, 7, +1)       # p3a, p8a, puis C8, C7, C6, C5, C4
    pts = [five[4], five[3], five[2], seven[6], seven[5], seven[4], seven[3], seven[2], p3a, p8a]
    M["azulene"] = _mol("azulène (C1–C3 cycle à 5, C4–C8 cycle à 7, C3a, C8a)", pts, ["C"] * 10,
                        names=["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C3a", "C8a"])
    # triangulène (non kékuléen) : 6 hexagones en triangle
    tri = [(0, 0), (W, 0), (2 * W, 0), (W / 2, 1.5 * R), (3 * W / 2, 1.5 * R), (W, 3 * R)]
    pts = all_hex_vertices(tri)
    M["triangulene"] = _mol("triangulène C₂₂H₁₂ (non kékuléen)", pts, ["C"] * len(pts))
    # isomères du pentane : graphes du squelette carboné (indices topologiques)
    M["n_pentane"] = zigzag(5, "n-pentane (squelette carboné)")
    c = (0.0, 0.0)
    iso = [(-2 * W / 2, 0.35), (-W / 2, -0.35), (0.0, 0.35), (W / 2, -0.35), (0.0, 0.35 + B)]
    M["isopentane"] = _mol("isopentane (2-méthylbutane, squelette)", [(-W, -0.35), (-W / 2, 0.35), (0, -0.35), (W / 2, 0.35), (-W / 2, 0.35 + B)],
                           ["C"] * 5, [(0, 1), (1, 2), (2, 3), (1, 4)])
    M["neopentane"] = _mol("néopentane (2,2-diméthylpropane, squelette)", [c, (B, 0), (-B, 0), (0, B), (0, -B)], ["C"] * 5,
                           [(0, 1), (0, 2), (0, 3), (0, 4)])
    M["c60"] = c60()
    return M


def _ring_on(p, q, n, side):
    """Polygone régulier à n côtés construit sur le segment p→q, du côté `side` (+1 : gauche de p→q) ;
    renvoie les sommets p, q, puis les suivants en tournant."""
    ang = 2 * math.pi / n
    pts = [p, q]
    dx, dy = q[0] - p[0], q[1] - p[1]
    a = math.atan2(dy, dx)
    for _ in range(n - 2):
        a += side * ang
        x, y = pts[-1]
        pts.append((x + B * math.cos(a), y + B * math.sin(a)))
    return pts


def c60():
    """C₆₀ (icosaèdre tronqué), coordonnées 3D, liaisons de 1,40 Å ; projection (x, y) pour la page."""
    phi = (1 + 5 ** 0.5) / 2
    base = [(0, 1, 3 * phi), (1, 2 + phi, 2 * phi), (phi, 2, 2 * phi + 1)]
    pts = set()
    for v in base:
        for s in product((1, -1), repeat=3):
            w = tuple(c * t for c, t in zip(v, s))
            for k in range(3):                    # permutations cycliques
                pts.add(tuple(round(w[(i + k) % 3], 9) for i in range(3)))
    pts = sorted(pts)
    assert len(pts) == 60, len(pts)
    f = B / 2                                     # arête 2 → 1,40 Å
    P = [(x * f, y * f, z * f) for x, y, z in pts]
    bonds = [(i, j) for i in range(60) for j in range(i + 1, 60) if abs(math.dist(P[i], P[j]) - B) < 0.01]
    assert len(bonds) == 90, len(bonds)
    return _mol("fullerène C₆₀ (3D)", P, ["C"] * 60, bonds)

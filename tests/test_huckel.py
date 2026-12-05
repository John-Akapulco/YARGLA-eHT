#!/usr/bin/env python3
"""Tests de scripts/huckel.py (Hückel simple : descripteurs).

  python tests/test_huckel.py            (numpy requis ; matplotlib pour le test de la figure ; RDKit facultatif)

Cas de manuel (éthylène, allyle, butadiène, benzène, pyridine, acroléine…), vérification par différences finies des
polarisabilités, et comparaison aux 51 molécules du TP calculées par la page /huckel (examples/09_huckel/resultats.json,
écrit par tests/check_huckel.js) : les deux mises en œuvre doivent donner les mêmes nombres.
"""
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import huckel as H  # noqa: E402

CAT = json.loads((ROOT / "examples" / "09_huckel" / "molecules.json").read_text(encoding="utf-8"))
REF = json.loads((ROOT / "examples" / "09_huckel" / "resultats.json").read_text(encoding="utf-8"))


def chain(n, types=None):
    t = types or ["C"] * n
    return {"atoms": t, "bonds": [[i, i + 1] for i in range(1, n)]}


def ring(n, types=None):
    d = chain(n, types)
    d["bonds"].append([n, 1])
    return d


class Reference(unittest.TestCase):
    def assertVec(self, a, b, tol=1e-3):
        self.assertEqual(len(a), len(b))
        for u, v in zip(a, b):
            self.assertAlmostEqual(u, v, delta=tol)

    def test_ethylene(self):
        r = H.run_huckel(chain(2))
        self.assertVec(r.orbital_energies, [1, -1])
        self.assertAlmostEqual(r.p[0], 1.0)
        self.assertAlmostEqual(r.DE, 0.0)
        self.assertAlmostEqual(r.gap, 2.0)
        self.assertEqual(r.n_kekule, 1)
        self.assertEqual(r.hosoya_index, 2)

    def test_allyl(self):
        s2 = math.sqrt(2)
        for charge, n_pi, mult in ((1, 2, 1), (0, 3, 2), (-1, 4, 1)):
            r = H.run_huckel(chain(3), charge=charge)
            self.assertEqual(r.n_pi, n_pi)
            self.assertVec(r.orbital_energies, [s2, 0, -s2])
            self.assertAlmostEqual(r.DE, 2 * s2 - 2, places=6)          # 0,828 β pour les trois espèces
            self.assertEqual(r.multiplicity, mult)
            self.assertAlmostEqual(sum(r.Q), charge, places=8)
        rad = H.run_huckel(chain(3))
        self.assertVec(rad.spin_density, [0.5, 0, 0.5])
        self.assertAlmostEqual(rad.hyperfine_McConnell[0], -1.15)         # −2,3 mT × 0,5
        self.assertVec(rad.f_minus, rad.f_plus)                            # SOMO : f⁺ = f⁻
        self.assertFalse(rad.closed_shell)

    def test_butadiene(self):
        r = H.run_huckel(chain(4))
        self.assertVec(r.orbital_energies, [1.618, 0.618, -0.618, -1.618])
        self.assertAlmostEqual(r.DE, 0.472, delta=1e-3)
        self.assertVec(r.p, [0.894, 0.447, 0.894])
        self.assertVec(r.free_valence, [0.838, 0.391, 0.391, 0.838])
        self.assertEqual(r.hosoya_index, 5)
        self.assertEqual(r.char_poly, [1, 0, -3, 0, 1])
        self.assertEqual(r.aromaticity_rule["verdict"], "acyclique : non applicable")

    def test_benzene(self):
        r = H.run_huckel(ring(6))
        self.assertVec(r.orbital_energies, [2, 1, 1, -1, -1, -2])
        self.assertAlmostEqual(r.DE, 2.0, places=8)
        self.assertAlmostEqual(r.REPE, 0.065, delta=1e-3)                  # Hess–Schaad 1971
        self.assertVec(r.p, [2 / 3] * 6)
        self.assertVec(r.f_minus, [1 / 6] * 6, tol=1e-9)                   # moyenne sur la HO doublement dégénérée
        self.assertVec(r.f_plus, [1 / 6] * 6, tol=1e-9)
        self.assertVec(r.pol_self, [0.398] * 6)                            # Coulson–Longuet-Higgins
        self.assertVec(r.L_plus, [2.536] * 6)                              # Wheland
        self.assertEqual(r.n_kekule, 2)
        self.assertEqual(r.hosoya_index, 18)
        self.assertEqual(r.char_poly, [1, 0, -6, 0, 9, 0, -4])
        self.assertAlmostEqual(r.graph_energy, 8.0)
        self.assertAlmostEqual(r.randic_index, 3.0)
        self.assertIn("aromatique (4n+2)", r.aromaticity_rule["verdict"])
        self.assertEqual([g for _, g in r.degeneracies], [1, 2, 2, 1])
        self.assertTrue(all(v["ok"] for v in r.checks.values()))

    def test_cyclobutadiene_triplet(self):
        r = H.run_huckel(ring(4))
        self.assertEqual(r.multiplicity, 3)                                # Hund : niveau x = 0 doublement dégénéré
        self.assertVec(r.spin_density, [0.5] * 4)
        self.assertIn("antiaromatique", r.aromaticity_rule["verdict"])
        self.assertIn("Baird", r.aromaticity_rule["triplet"])
        self.assertIsNone(r.pol_self)

    def test_pyridine(self):
        r = H.run_huckel(ring(6, ["N", "C", "C", "C", "C", "C"]))
        self.assertEqual(r.n_pi, 6)
        self.assertLess(r.Q[0], 0)                                         # N chargé négativement
        self.assertGreater(r.Q[1], 0)                                      # C2 (α) positif
        self.assertGreater(r.Q[1], r.Q[2])                                 # C2 > C3
        self.assertAlmostEqual(sum(r.Q), 0, places=8)
        self.assertAlmostEqual(sum(r.q), 6, places=8)
        self.assertAlmostEqual(r.DE, 1.988, delta=1e-3)                    # proche du benzène (2β) : h_N perturbe peu
        self.assertIsNone(r.REPE)

    def test_acrolein(self):
        r = H.run_huckel(chain(4, ["C", "C", "C", "O"]))
        self.assertAlmostEqual(r.DE, 0.523, delta=1e-3)                    # E_π − E(éthylène) − E(méthanal)
        self.assertLess(r.Q[3], 0)
        self.assertGreater(r.Q[2], 0)
        self.assertGreater(r.Q[0], 0)                                      # C1 (β) électrophile : addition 1,4

    def test_polarisabilities_finite_difference(self):
        mol = H.molecule_from_dict(chain(4, ["C", "C", "C", "O"]))
        r = H.run_huckel(mol)
        d = 1e-5
        for m in range(mol.n):                                             # π_μμ = ∂q_μ/∂h_μ
            mp = H.molecule_from_dict(chain(4, ["C", "C", "C", "O"]))
            mp.atoms[m].h += d
            mm = H.molecule_from_dict(chain(4, ["C", "C", "C", "O"]))
            mm.atoms[m].h -= d
            num = (H.run_huckel(mp).q[m] - H.run_huckel(mm).q[m]) / (2 * d)
            self.assertAlmostEqual(r.pol_self[m], num, delta=1e-5)
        for b in range(len(mol.bonds)):                                    # ∂p_b/∂k_b
            def with_k(dk):
                mm = H.molecule_from_dict(chain(4, ["C", "C", "C", "O"]))
                i, j, k = mm.bonds[b]
                mm.bonds[b] = (i, j, k + dk)
                return H.run_huckel(mm).p[b]
            num = (with_k(d) - with_k(-d)) / (2 * d)
            self.assertAlmostEqual(r.pol_bond[b][b], num, delta=1e-5)

    def test_degenerate_basis_invariance(self):
        """Les densités frontières ne dépendent pas de la base choisie dans un niveau dégénéré."""
        a = H.run_huckel(ring(6))
        d = ring(6)
        d["bonds"] = list(reversed(d["bonds"]))                            # autre ordre : autres vecteurs propres
        b = H.run_huckel(d)
        self.assertVec(a.f_minus, b.f_minus, tol=1e-10)

    def test_kekule_counts(self):
        for key, nk in (("naphtalene", 3), ("anthracene", 4)):
            self.assertEqual(H.run_huckel(CAT[key]).n_kekule, nk)


class SameAsPage(unittest.TestCase):
    """Mêmes nombres que la page /huckel pour les 51 molécules du TP."""

    def test_catalogue(self):
        for key, ref in REF.items():
            with self.subTest(key=key):
                r = H.run_huckel(CAT[key])
                self.assertEqual(r.types, ref["types"])
                self.assertEqual(r.n_pi, ref["ne"])
                np.testing.assert_allclose(r.orbital_energies, ref["x"], atol=1.5e-3)
                np.testing.assert_allclose(r.Q, ref["q"], atol=1.5e-3)
                np.testing.assert_allclose(r.p, ref["p"], atol=1.5e-3)
                np.testing.assert_allclose(r.E_pi, ref["Epi"], atol=1.5e-3)
                np.testing.assert_allclose(r.S_E, ref["Selec"], atol=1.5e-3)
                np.testing.assert_allclose(r.S_N, ref["Snuc"], atol=1.5e-3)
                for m, F in enumerate(ref["F"]):
                    if F is not None:
                        self.assertAlmostEqual(r.free_valence[m], F, delta=1.5e-3)
                if ref["Edeloc"] is not None:                              # polyènes, aromatiques pairs : n/2 éthylènes
                    self.assertAlmostEqual(r.DE, ref["Edeloc"], delta=1.5e-3)
                self.assertTrue(all(v["ok"] is not False for v in r.checks.values()), r.checks)


class Subjects(unittest.TestCase):
    """Données des sujets d'étude (/huckel/sujets) : molécules présentes et calculables, types connus de la page."""

    def test_subject_molecules(self):
        D = json.loads((ROOT / "examples" / "09_huckel" / "sujets.json").read_text(encoding="utf-8"))
        M = json.loads((ROOT / "examples" / "09_huckel" / "molecules_sujets.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(D["sujets"]), 28)
        cats = {c["key"] for c in D["categories"]}
        for s in D["sujets"]:
            self.assertIn(s["cat"], cats)
            for f in ("problematique", "hypotheses", "questions", "mise_en_oeuvre", "tableau", "analyse"):
                self.assertTrue(s[f], (s["key"], f))
            for m in s["molecules"]:
                self.assertIn(m["mol"], M)
        for k, d in M.items():
            if k == "c60":
                continue
            with self.subTest(mol=k):
                self.assertTrue(all(a["type"] in H.DEFAULT_PARAMS["atoms"] for a in d["atomes"]))
                r = H.run_huckel(d)
                self.assertTrue(all(v["ok"] is not False for v in r.checks.values()))


class Outputs(unittest.TestCase):
    def test_cli_json_csv_plot(self):
        with tempfile.TemporaryDirectory() as t:
            out, pre, png = Path(t, "r.json"), Path(t, "tab"), Path(t, "f.png")
            cmd = [sys.executable, str(ROOT / "scripts" / "huckel.py"), str(ROOT / "examples" / "09_huckel" / "molecules.json"),
                   "--key", "pyrrole", "--out", str(out), "--csv", str(pre), "--quiet"]
            try:
                import matplotlib  # noqa: F401
                cmd += ["--plot", str(png)]
            except ImportError:
                png = None
            subprocess.run(cmd, check=True, capture_output=True)
            d = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(d["n_pi"], 6)
            self.assertEqual(d["index_base"], 1)
            self.assertTrue(Path(f"{pre}_atomes.csv").exists() and Path(f"{pre}_liaisons.csv").exists())
            if png:
                self.assertGreater(png.stat().st_size, 10000)

    def test_alpha_beta_eV(self):
        r = H.run_huckel(chain(2), params={"alpha_eV": -6.6, "beta_eV": -2.7})
        G = r.global_reactivity
        self.assertTrue(G["in_eV"])
        self.assertAlmostEqual(G["IP"], 9.3)                               # −α − x_HO β = 6,6 + 2,7
        self.assertAlmostEqual(G["EA"], 3.9)
        self.assertAlmostEqual(G["eta"], 2.7)
        self.assertAlmostEqual(G["omega"], 6.6 ** 2 / 5.4)

    @unittest.skipUnless(importlib.util.find_spec("rdkit"), "RDKit absent")
    def test_smiles(self):
        r = H.run_huckel("c1ccncc1")
        self.assertEqual(sorted(r.types), ["C"] * 5 + ["N"])
        r = H.run_huckel("c1cc[nH]c1")
        self.assertIn("N:", r.types)
        self.assertEqual(r.n_pi, 6)
        r = H.run_huckel("C=CC=O")
        self.assertAlmostEqual(r.DE, 0.523, delta=1e-3)
        r = H.run_huckel("[cH-]1cccc1")
        self.assertEqual((r.n_pi, r.charge), (6, -1))


if __name__ == "__main__":
    unittest.main(verbosity=1)

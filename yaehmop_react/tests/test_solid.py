"""Étape 7 : solides (EHTB) — charges avec poids des points k, f± par fenêtres de PDOS, mollesse au niveau de Fermi.
Structures : ase.build.bulk (NaCl a = 5,64 Å ; diamant a = 3,567 Å ; Na cc maille cubique a = 4,23 Å ; Al cfc a = 4,05 Å)."""
import numpy as np
import pytest

from yaehmop_react import solid
from conftest import needs_bind, DATA

SOL = DATA / "solids"
_cache = {}


def R(name, kmesh):
    if name not in _cache:
        _cache[name] = solid.run_crystal(SOL / f"{name}.POSCAR", kmesh)
    return _cache[name]


@needs_bind
@pytest.mark.parametrize("name,kmesh", [("NaCl", (4, 4, 4)), ("C", (4, 4, 4)), ("Na", (8, 8, 8)), ("Al", (10, 10, 10))])
def test_checks_and_neutrality(name, kmesh):
    d, s = solid.reactivity(R(name, kmesh))
    assert all(v["ok"] for v in d["checks"].values()), d["checks"]
    assert abs(d["Q_lowdin"].sum()) < 1e-8 and abs(d["Q_mulliken"].sum()) < 1e-8


@needs_bind
def test_complex_hamiltonian_read():
    r = R("NaCl", (4, 4, 4))
    assert any(np.iscomplexobj(H) and np.abs(H.imag).max() > 1e-3 for H in r.H)    # k ≠ 0 : H(k) complexe
    for H, S in zip(r.H, r.S):
        assert np.allclose(H, H.conj().T) and np.linalg.eigvalsh(S).min() > 0


@needs_bind
def test_nacl_band_edges():
    d, _ = solid.reactivity(R("NaCl", (4, 4, 4)))                  # Na, Cl
    assert not d["metal"] and d["gap"] > 1
    assert d["Q_lowdin"][0] > 0 > d["Q_lowdin"][1]
    assert d["f_minus"][1] > 0.95                                  # sommet de la bande de valence : Cl 3p
    assert d["f_plus"][0] > d["f_plus"][1]                         # bas de la bande de conduction : surtout Na


@needs_bind
def test_diamond_symmetric():
    d, _ = solid.reactivity(R("C", (4, 4, 4)))
    assert not d["metal"] and np.allclose(d["f_minus"], 0.5) and np.allclose(d["f_plus"], 0.5)


@needs_bind
@pytest.mark.parametrize("name,kmesh", [("Na", (8, 8, 8)), ("Al", (10, 10, 10))])
def test_metal_softness(name, kmesh):
    d, _ = solid.reactivity(R(name, kmesh))
    assert d["metal"] and d["S"] > 0.05
    assert np.allclose(d["s_local"], d["s_local"].mean(), rtol=1e-6)   # atomes équivalents : mollesse uniforme
    assert d["f_zero"].sum() == pytest.approx(1)


def test_fill_partial():
    eps = np.array([[0.0, 1.0], [0.5, 2.0]])
    occ = solid.fill(eps, np.array([0.5, 0.5]), 3)                   # 3 électrons : 0, 0.5 pleins, 1.0 à moitié
    assert np.allclose(occ, [[2, 2], [2, 0]])
    occ = solid.fill(eps, np.array([0.5, 0.5]), 2.5)
    assert (np.array([0.5, 0.5])[:, None] * occ).sum() == pytest.approx(2.5)
    assert occ[0, 1] == pytest.approx(1.0)

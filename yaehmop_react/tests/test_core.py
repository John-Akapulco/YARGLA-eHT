"""Étape 1 : résolution HC = SCε, base de Löwdin, occupations, accord avec bind."""
import numpy as np
import pytest

from yaehmop_react import core
from conftest import needs_bind, bind_run


@needs_bind
@pytest.mark.parametrize("name", ["h2o", "benzene", "naphthalene", "co2", "nh3", "pentacene"])
def test_energies_match_bind(name):
    r = bind_run(name)
    s = core.from_run(r)
    dev, ok = core.compare_with_bind(s.eps, r)
    assert ok, f"{name} : écart {dev:.2e} eV"
    assert dev < 5e-6


@needs_bind
@pytest.mark.parametrize("name", ["h2o", "benzene", "naphthalene"])
def test_normalisation_and_lowdin(name):
    s = core.from_run(bind_run(name))
    n = len(s.eps)
    assert np.allclose(s.C.T @ s.S @ s.C, np.eye(n), atol=1e-10)
    assert np.allclose(s.Ct.T @ s.Ct, np.eye(n), atol=1e-10)
    assert np.allclose(s.S_half @ s.S_half, s.S, atol=1e-10)
    assert np.allclose(s.S_half @ s.S_mhalf, np.eye(n), atol=1e-10)
    assert abs(s.occ.sum() - s.n_el) < 1e-10


def test_occupations_degenerate_and_spin():
    eps = np.array([-10.0, -5.0, -5.0 + 1e-5, 0.0])
    occ, a, b = core.occupations(eps, 4)                 # 2 électrons dans un niveau doublement dégénéré
    assert np.allclose(occ, [2, 1, 1, 0])
    assert np.allclose(a - b, [0, 1, 1, 0])              # Hund : triplet
    occ, a, b = core.occupations(eps, 4, spin=0)         # singulet imposé : 1 α + 1 β répartis sur le niveau
    assert np.allclose(occ, [2, 1, 1, 0]) and np.allclose(a - b, 0)
    f = core.frontier(eps, occ)
    assert f.open_shell and f.homo_level == [1, 2] and f.lumo_level == [1, 2]
    occ, a, b = core.occupations(eps, 3)
    assert np.allclose(occ, [2, 0.5, 0.5, 0]) and np.isclose((a - b).sum(), 1)
    with pytest.raises(ValueError):
        core.occupations(eps, 9)


def test_singular_overlap():
    with pytest.raises(ValueError):
        core.sqrt_overlap(np.array([[1.0, 1.0], [1.0, 1.0]]))


@needs_bind
def test_benzene_degenerate_frontier():
    s = core.from_run(bind_run("benzene"))
    assert len(s.front.homo_level) == 2 and len(s.front.lumo_level) == 2     # e1g, e2u
    assert not s.front.open_shell


def test_orbital_kinds():
    from yaehmop_react.io import orb_kind
    assert [orb_kind(x) for x in ("2s", "2px", "3dx2y2", "3z2", "3dyz", "4fxyz", "1s")] == ["s", "p", "d", "d", "d", "f", "s"]


@needs_bind
def test_orbital_table_h2o():
    r = bind_run("h2o")
    assert r.orb_type == ["s", "p", "p", "p", "s", "s"]
    assert list(r.orb_atom) == [0, 0, 0, 0, 1, 2]
    assert list(r.Z) == [6, 1, 1] and r.n_electrons == 8

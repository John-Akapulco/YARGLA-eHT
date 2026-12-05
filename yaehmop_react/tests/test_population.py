"""Étape 2 : charges de Mulliken et de Löwdin, indices de Wiberg et de Mayer."""
import numpy as np
import pytest

from yaehmop_react import core, population as pop
from conftest import needs_bind, bind_run

MOLS = ["h2o", "nh3", "co2", "benzene", "naphthalene", "aniline", "pyridine"]


@needs_bind
@pytest.mark.parametrize("name", MOLS)
def test_sums_and_idempotency(name):
    s = core.from_run(bind_run(name))
    d = pop.populations(s)
    assert all(v["ok"] is not False for v in d["checks"].values()), d["checks"]
    assert abs(d["Q_lowdin"].sum()) < 1e-8 and abs(d["Q_mulliken"].sum()) < 1e-8


@needs_bind
@pytest.mark.parametrize("name", MOLS)
def test_mulliken_matches_bind(name):
    r = bind_run(name)
    s = core.from_run(r)
    assert np.allclose(pop.populations(s)["Q_mulliken"], r.mulliken_bind, atol=2e-6)


@needs_bind
def test_charged_and_open_shell():
    r = bind_run("benzene", charge=1)                   # cation : HO e1g doublement dégénérée à moitié vide
    s = core.from_run(r)
    d = pop.populations(s)
    assert abs(d["Q_lowdin"].sum() - 1) < 1e-8 and s.front.open_shell
    # moyenne sur le niveau e1g (tolérance 1e-3 eV) : les six carbones gardent la même charge
    assert np.ptp(d["Q_lowdin"][:6]) < 1e-5
    # bind ne tient pour dégénérés que des niveaux à moins de 1e-6 eV (DEGEN_TOL) : avec cette tolérance, on
    # retrouve exactement ses charges, où le trou occupe une seule des deux OM quasi dégénérées
    sb = core.from_run(r, deg_tol=1e-6)
    assert np.allclose(pop.populations(sb)["Q_mulliken"], r.mulliken_bind, atol=2e-6)
    # invariance par rotation dans le niveau dégénéré
    g = s.front.homo_level
    th = 0.7
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    s.Ct[:, g] = s.Ct[:, g] @ R
    s.C[:, g] = s.C[:, g] @ R
    d2 = pop.populations(s)
    assert np.allclose(d["q_lowdin"], d2["q_lowdin"], atol=1e-12)
    assert np.allclose(d["q_mulliken"], d2["q_mulliken"], atol=1e-12)


@needs_bind
def test_bond_orders():
    s = core.from_run(bind_run("ethylene"))
    d = pop.populations(s)
    W, B = d["wiberg"], d["mayer"]
    assert 1.9 < W[0, 1] < 2.1 and 1.8 < B[0, 1] < 2.2              # C=C double
    s = core.from_run(bind_run("ethane"))
    assert 0.9 < pop.populations(s)["wiberg"][0, 1] < 1.1             # C–C simple
    s = core.from_run(bind_run("benzene"))
    W = pop.populations(s)["wiberg"]
    assert 1.3 < W[0, 1] < 1.6                                        # aromatique ≈ 1,4–1,5
    assert np.allclose(W, W.T) and np.allclose(pop.populations(s)["mayer"], pop.populations(s)["mayer"].T)

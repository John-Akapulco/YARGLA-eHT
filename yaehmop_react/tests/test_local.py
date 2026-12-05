"""Étape 4 : indices de Fukui, descripteur dual, mollesse et électrophilicité locales."""
import numpy as np
import pytest

from yaehmop_react import core, local, population as pop
from conftest import needs_bind, bind_run


def L(name, **kw):
    r = bind_run(name)
    s = core.from_run(r)
    return local.from_run(s, r, **kw), s, r


@needs_bind
@pytest.mark.parametrize("name", ["h2o", "co2", "benzene", "naphthalene", "azulene", "pyridine", "acrolein", "aniline"])
@pytest.mark.parametrize("mode", ["lowdin", "mulliken"])
def test_sum_rules(name, mode):
    d, s, _ = L(name, mode=mode)
    assert all(c["ok"] for c in d["checks"].values())
    assert d["f_zero"].sum() == pytest.approx(1) and abs(d["dual"].sum()) < 1e-10
    assert d["s_plus"].sum() == pytest.approx(d["global_frontier"]["S"])


@needs_bind
def test_benzene_uniform_degenerate():
    d, s, _ = L("benzene")
    assert len(d["lowdin"]["homo_level"]) == 2
    assert np.ptp(d["f_minus"][:6]) < 1e-4 and np.ptp(d["f_plus"][:6]) < 1e-4
    assert d["f_minus"][:6] == pytest.approx(np.full(6, 1 / 6), abs=2e-3)     # Löwdin : H presque absents


@needs_bind
def test_naphthalene_alpha_beta():
    d, *_ = L("naphthalene")
    fm, fp = d["f_minus"], d["f_plus"]
    assert fm[0] > fm[1] and fm[3] > fm[2]                                    # α (C1, C4) > β (C2, C3)
    assert np.allclose(fp[:10], fm[:10], atol=0.02)                           # alternant : f⁺ ≈ f⁻


@needs_bind
def test_azulene_dual():
    d, *_ = L("azulene")                                                      # C1 C2 C3 C3a C4 C5 C6 C7 C8 C8a
    df = d["dual"]
    assert df[0] < 0 and df[2] < 0                                            # C1, C3 nucléophiles
    assert df[4] > 0 and df[6] > 0 and df[8] > 0                              # C4, C6, C8 électrophiles


@needs_bind
def test_pyridine():
    d, s, _ = L("pyridine", pi=True)                                          # N1 C2 C3 C4 C5 C6
    fp = d["f_plus"]
    assert fp[1] > fp[2] and fp[3] > fp[2] and fp[5] > fp[4]                  # C2, C4 > C3
    assert pop.populations(s)["Q_lowdin"][0] < 0
    dn, *_ = L("pyridine")                                                    # sans option π : HO = doublet n de N
    assert dn["f_minus"][0] > 0.4


@needs_bind
def test_acrolein():
    d, *_ = L("acrolein", pi=True)                                            # O1 C2 C3 C4
    fp = d["f_plus"]
    # C2 (carbonyle) et C4 (β) dominent, C3 et O faibles. En Hückel simple (h_O = 1, k = 1) f⁺(C4) = 0,43 >
    # f⁺(C2) = 0,33 ; en EHT l'ordre s'inverse (C2 ≈ 0,47, C4 ≈ 0,36), en Löwdin comme en Mulliken (docs/formulas.md)
    top = set(np.argsort(-fp[:4])[:2])
    assert top == {1, 3} and fp[3] > 0.3


@needs_bind
def test_butadiene_terminal():
    d, *_ = L("butadiene")
    assert d["f_minus"][0] > d["f_minus"][1] and d["f_plus"][0] > d["f_plus"][1]


def test_open_shell_frontier():
    # niveau dégénéré à moitié rempli : HO = BV = SOMO, f⁺ = f⁻
    H = np.diag([-12.0, -10.0, -10.0, -8.0])
    s = core.build(H, np.eye(4), [0, 1, 2, 3], [1, 1, 1, 1], 4)
    d = local.local_reactivity(s)
    assert np.allclose(d["f_minus"], d["f_plus"]) and np.allclose(d["f_minus"], [0, 0.5, 0.5, 0])
    assert d["s_plus"] is None and d["omega_plus"] is None

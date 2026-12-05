"""Étape 5 : polarisabilités (validées par différence finie), superdélocalisabilités, énergies de localisation."""
import numpy as np
import pytest

from yaehmop_react import core, local, response as rs
from conftest import needs_bind, bind_run


def sol(name):
    r = bind_run(name)
    return core.from_run(r), r


@needs_bind
def test_wolfsberg_helmholz_reproduces_bind():
    for m in ("h2o", "pyridine", "acrolein"):
        s, _ = sol(m)
        assert np.abs(rs.wolfsberg_helmholz(np.diag(s.H), s.S) - s.H).max() < 1e-10


@needs_bind
@pytest.mark.parametrize("name", ["acrolein", "butadiene", "pyridine", "benzene", "h2o"])
@pytest.mark.parametrize("mode", ["lowdin", "hii", "full_response"])
def test_polarizabilities_finite_difference(name, mode):
    s, _ = sol(name)
    P = rs.polarizabilities(s, mode)
    F = rs.finite_difference_polarizabilities(s, mode, h=1e-3)
    assert np.abs(P - F).max() <= 1e-4 * np.abs(P).max()
    assert np.abs(P.sum(axis=1)).max() < 1e-9                  # charge totale conservée
    assert np.all(np.diag(P) < 0)                              # monter les niveaux de A vide A
    if mode == "lowdin":
        assert np.allclose(P, P.T, atol=1e-10)


@needs_bind
def test_superdelocalizability_aniline():
    s, r = sol("aniline")                                      # N C1(ipso) C2(o) C3(m) C4(p) C5(m) C6(o)
    pw = local.pi_weights(s, r.orb_type, local.plane_normal(r.xyz, r.symbols)[0])
    for w in (None, pw):
        SE = rs.superdelocalizability(s, pi_w=w)["S_E"]
        assert min(SE[2], SE[4], SE[6]) > max(SE[3], SE[5])


@needs_bind
def test_superdelocalizability_limit():
    # ε_R → ε_HO : le terme HO domine et S_E normalisé tend vers f⁻
    s, r = sol("naphthalene")
    eh = s.eps[s.front.homo]
    SE = rs.superdelocalizability(s, eps_R=eh + 1e-6)["S_E"]
    assert np.allclose(SE / SE.sum(), local.fukui(s)["f_minus"], atol=1e-4)


@needs_bind
def test_localization_energies_order():
    Lb = rs.localization_energies(*sol("benzene"), atoms=[0])["L_plus"][0]
    Ln = rs.localization_energies(*sol("naphthalene"), atoms=[0, 1])["L_plus"]      # α, β
    La = rs.localization_energies(*sol("anthracene"), atoms=[4, 13, 0])["L_plus"]    # C9, α (C1), β (C2)
    assert La[0] < Ln[0] < Lb
    assert Ln[0] < Ln[1] and La[0] < La[1] < La[2]
    d = rs.localization_energies(*sol("benzene"), atoms=[0])
    assert d["experimental"] and d["L_minus"][0] > 0 and d["L_rad"][0] > 0

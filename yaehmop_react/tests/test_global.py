"""Étape 3 : descripteurs globaux (valeurs analytiques et tendances)."""
import pytest

from yaehmop_react import core, global_cdft as g
from conftest import needs_bind, bind_run


def test_analytic_values():
    d = g.cdft(-9.0, -1.0)                       # IP = 9, EA = 1
    assert d["IP"] == 9 and d["EA"] == 1 and d["gap"] == 8
    assert d["chi"] == 5 and d["mu"] == -5 and d["eta"] == 4
    assert d["S"] == pytest.approx(1 / 8)
    assert d["omega"] == pytest.approx(25 / 8)
    assert d["omega_plus"] == pytest.approx((9 + 3) ** 2 / (16 * 8))
    assert d["omega_minus"] == pytest.approx((27 + 1) ** 2 / (16 * 8))
    assert d["Delta_N_max"] == pytest.approx(5 / 4)
    f = g.cdft(-9.0, -1.0, eta="full")
    assert f["eta"] == 8 and f["S"] == pytest.approx(1 / 8) and f["omega"] == pytest.approx(25 / 16)
    assert g.cdft(-9.0, -1.0, ref_homo=-9.5)["nucleophilicity"] == pytest.approx(0.5)
    with pytest.raises(ValueError):
        g.cdft(-9, -1, eta="x")


def test_open_shell_and_transfer():
    d = g.cdft(-5.0, -5.0)
    assert d["S"] is None and d["omega"] is None and "note" in d
    a, b = g.cdft(-10.0, -2.0), g.cdft(-8.0, 0.0)     # μ_A = −6, μ_B = −4 : A reçoit
    assert g.charge_transfer(a, b) == pytest.approx(2 / 8)
    assert g.charge_transfer(b, a) == pytest.approx(-2 / 8)


@needs_bind
def test_acenes_hardness_decreases():
    etas = [g.from_solution(core.from_run(bind_run(m)))["eta"] for m in ("benzene", "naphthalene", "anthracene", "tetracene", "pentacene")]
    assert all(x > y for x, y in zip(etas, etas[1:])), etas


@needs_bind
def test_aniline_ip_below_benzene():
    ip_b = g.from_solution(core.from_run(bind_run("benzene")))["IP"]
    ip_a = g.from_solution(core.from_run(bind_run("aniline")))["IP"]
    assert ip_a < ip_b

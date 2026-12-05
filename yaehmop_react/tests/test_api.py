"""Étape 6 : API run_react, sorties JSON et CSV, ligne de commande."""
import json

import numpy as np
import pytest

from yaehmop_react import cli
from yaehmop_react.api import run_react
from conftest import needs_bind, DATA


@needs_bind
def test_run_react_pyridine(tmp_path):
    r = run_react(DATA / "pyridine.xyz", pi=True, localization=[2, 3, 4], polarizability="full_response")
    assert all(v["ok"] is not False for v in r.checks.values()), r.checks
    d = json.loads(r.to_json(tmp_path / "r.json"))
    assert d["atoms"][0]["label"] == "N1" and d["atoms"][0]["L_plus"] is None
    L = [d["atoms"][k]["L_plus"] for k in (1, 2, 3)]
    assert L[1] == min(L)                                      # substitution électrophile en C3
    assert d["global"]["eta"] == pytest.approx(d["global"]["gap"] / 2)
    assert any(b["bond"] == "N1–C2" for b in d["bonds"])
    rows = r.to_csv(tmp_path / "r.csv").splitlines()
    assert rows[0].startswith("atom,Q_mulliken") and len(rows) == 12
    assert "~" in d["options"]["bind"] or not d["options"]["bind"].startswith("/Users")
    assert "Contrôles : tous satisfaits" in r.table()


@needs_bind
def test_cli_yaml_inline_and_xyz(tmp_path, capsys):
    (tmp_path / "w.yaml").write_text(
        "title: eau\ngeometry:\n  - [O, 0.0, 0.0, 0.117]\n  - [H, 0.0, 0.757, -0.467]\n  - [H, 0.0, -0.757, -0.467]\n"
        "eta: full\npolarizability: hii\n", encoding="utf-8")
    assert cli.main([str(tmp_path / "w.yaml"), "--out", str(tmp_path / "w.json"), "--table"]) == 0
    out = capsys.readouterr().out
    assert "== eau ==" in out and "O1–H2" in out
    d = json.loads((tmp_path / "w.json").read_text())
    assert d["global"]["eta_convention"] == "full" and d["global"]["eta"] == pytest.approx(d["global"]["gap"])
    assert np.isclose(sum(a["Q_lowdin"] for a in d["atoms"]), 0, atol=1e-6)
    assert cli.main([str(DATA / "benzene.xyz"), "--charge", "1"]) == 0            # cation : couche ouverte
    assert "non définis" in capsys.readouterr().out


def test_cli_rejects_unknown_key(tmp_path):
    (tmp_path / "x.yaml").write_text("geometry: a.xyz\nfoo: 1\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        cli.main([str(tmp_path / "x.yaml")])

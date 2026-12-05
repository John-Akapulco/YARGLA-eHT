"""RDKit : contrôle croisé bind / rdEHTTools, géométrie depuis un SMILES (sautés sans RDKit)."""
import numpy as np
import pytest

from conftest import needs_bind, bind_run

pytest.importorskip("rdkit")
from yaehmop_react import rdkit_tools as rt  # noqa: E402
from yaehmop_react.api import run_react      # noqa: E402


@needs_bind
@pytest.mark.parametrize("name", ["h2o", "co2", "benzene", "naphthalene", "pyridine", "acrolein"])
def test_rdkit_eht_identical_to_bind(name):
    c = rt.cross_check(bind_run(name))
    assert c["dH"] == 0 and c["dS"] == 0                     # mêmes paramètres, même code
    assert c["deps"] < 1e-9                                  # critère de l'étape 1 (1e-6 eV) vérifié en double précision
    assert c["n_electrons"][0] == c["n_electrons"][1]
    assert c["dQ"] < 1e-6


@needs_bind
def test_rdkit_charged():
    c = rt.cross_check(bind_run("benzene", charge=1))
    assert c["dH"] == 0 and c["n_electrons"] == (29, 29.0)


def test_geometry_from_smiles():
    sym, xyz, q, warn = rt.geometry_from_smiles("c1ccncc1")
    assert sym[:6] == ["C", "C", "C", "N", "C", "C"] and sym.count("H") == 5 and q == 0
    d = np.linalg.norm(xyz[0] - xyz[1])
    assert 1.35 < d < 1.42 and "MMFF94" in warn[0]
    assert rt.geometry_from_smiles("C[NH3+]")[2] == 1
    with pytest.raises(ValueError):
        rt.geometry_from_smiles("C1CC")


@needs_bind
def test_run_react_smiles():
    r = run_react(smiles="O=CC=C", pi=True)                  # acroléine : O1 C2 C3 C4
    assert r.symbols[:4] == ["O", "C", "C", "C"] and r.options["smiles"] == "O=CC=C"
    assert set(np.argsort(-r.atoms["f_plus"][:4])[:2]) == {1, 3}
    assert any("MMFF94" in w for w in r.extra["warnings"])
    assert "geometry" in r.to_dict()


@needs_bind
def test_cli_smiles(tmp_path, capsys):
    from yaehmop_react import cli
    x = tmp_path / "pyr.xyz"
    assert cli.main(["--smiles", "c1ccncc1", "--pi", "--rdkit-check", "--save-xyz", str(x), "--table"]) == 0
    out = capsys.readouterr()
    assert "== c1ccncc1 ==" in out.out and "MMFF94" in out.err
    assert x.read_text().splitlines()[0] == "11"
    (tmp_path / "a.yaml").write_text("smiles: O=CC=C\npi: true\nrdkit_check: true\n", encoding="utf-8")
    assert cli.main([str(tmp_path / "a.yaml"), "--out", str(tmp_path / "a.json")]) == 0
    import json
    d = json.loads((tmp_path / "a.json").read_text())
    assert d["checks"]["rdkit_vs_bind"]["ok"] and d["options"]["smiles"] == "O=CC=C"

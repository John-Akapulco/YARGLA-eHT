"""Fixtures : calculs bind des molécules de tests/data (mis en cache pour la session)."""
from pathlib import Path

import pytest

from yaehmop_react import io

DATA = Path(__file__).parent / "data"

try:
    io.find_bind()
    HAVE_BIND = True
except FileNotFoundError:
    HAVE_BIND = False

needs_bind = pytest.mark.skipif(not HAVE_BIND, reason="bind (YAeHMOP) introuvable : définir EHT_BIND")
_cache = {}


def bind_run(name, charge=0):
    key = (name, charge)
    if key not in _cache:
        _cache[key] = io.run_molecule(DATA / f"{name}.xyz", charge=charge)
    return _cache[key]


@pytest.fixture
def run():
    return bind_run

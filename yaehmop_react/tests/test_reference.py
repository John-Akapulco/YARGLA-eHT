"""Étape 8 : les cas de référence de docs/reference_cases.py redonnent les valeurs documentées."""
import subprocess
import sys
from pathlib import Path

from conftest import needs_bind


@needs_bind
def test_reference_cases():
    script = Path(__file__).resolve().parent.parent / "docs" / "reference_cases.py"
    r = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert "0 écart(s)" in r.stdout

"""Run the self-check of each ``bin/`` helper script.

Each script under ``bin/`` carries its own ``--self-check``. This test runs
them so ``pytest`` reports a failure in continuous integration.
"""

import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parent.parent / "bin"
SCRIPTS = sorted(p.name for p in BIN.glob("*.py"))


@pytest.mark.parametrize("script", SCRIPTS)
def test_self_check(script: str) -> None:
    subprocess.run(
        [sys.executable, str(BIN / script), "--self-check"], check=True
    )

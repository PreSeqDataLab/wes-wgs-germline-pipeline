from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "bin"
FIXTURES = ROOT / "tests" / "fixtures"
sys.path.insert(0, str(BIN))


@pytest.fixture(scope="session")
def root() -> Path:
    return ROOT


@pytest.fixture(scope="session")
def fixtures() -> Path:
    return FIXTURES


@pytest.fixture(scope="session")
def run_script():
    def _run(script: str, *args: str, check: bool = True) -> subprocess.CompletedProcess:
        cmd = [sys.executable, str(BIN / script), *args]
        proc = subprocess.run(cmd, cwd=str(ROOT), text=True, capture_output=True)
        if check and proc.returncode != 0:
            raise AssertionError(
                f"command failed ({proc.returncode}): {' '.join(cmd)}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return proc

    return _run

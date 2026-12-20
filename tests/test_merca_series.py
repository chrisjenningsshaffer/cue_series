"""Checks for MERCA_SERIES.md: truncated theta series and KMR product formulae.

The scripts in scripts/merca/ write output files next to themselves, so each
test runs on a copy of the scripts in a temporary directory.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "merca"


@pytest.fixture(scope="module")
def scripts(tmp_path_factory):
    dst = tmp_path_factory.mktemp("merca") / "merca"
    shutil.copytree(SCRIPTS, dst, ignore=shutil.ignore_patterns("__pycache__"))
    return dst


def run(scripts, relpath, *args, timeout=1800):
    path = scripts / relpath
    out = subprocess.run(
        [sys.executable, path.name, *args],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout + path.with_suffix(".out").read_text()


def test_c615_positive_expansion(scripts):
    out = run(scripts, "c615/verify_proof.py")
    assert "ALL OK: True" in out
    assert "expansion == G_k: False" not in out


def test_c615_two_variable_positivity(scripts):
    out = run(scripts, "c615/twovar.py")
    assert "True" in out
    assert "False" not in out


@pytest.mark.slow
def test_c615_identities(scripts):
    out = run(scripts, "c615/verify_identities.py")
    assert "ALL OK: True" in out


@pytest.mark.slow
def test_merca_2022_asymmetric_half(scripts):
    out = run(scripts, "small/dprime.py", "120", "6", "20", "40", "10", "6", "800")
    assert "all signs as conjectured: True" in out
    assert "False" not in out


def test_kmr_second_class_proofs(scripts):
    out = run(scripts, "second_class/prove_hits.py")
    assert out.count("holds=True") >= 10
    assert "holds=False" not in out

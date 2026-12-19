"""Checks for NAHM_FAMILY.md: modular combinations of rank-two Nahm sums.

The scripts in scripts/nahm_family/ check each identity and step of the proofs,
and run the valence-formula proofs of the final theta identities. These tests
run them and check their output.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "nahm_family"


def run(relpath, timeout=1800):
    path = SCRIPTS / relpath
    out = subprocess.run(
        [sys.executable, path.name],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


@pytest.mark.parametrize("script", ["theta_identity1.py", "theta_identity2.py"])
def test_n3_theta_identities(script):
    out = run(f"n3/{script}")
    assert "valence-formula proof: True" in out
    assert "series check to t^400: True" in out


def test_n5_decomposition():
    assert "decomposition holds to q^50: True" in run("n567/verify5.py")


def test_n6():
    out = run("n567/verify6.py")
    assert "matches family agent's RHS: True" in out
    out = run("n567/theta6.py")
    assert "valence: True" in out


def test_n7_reduction():
    out = run("n567/theta7.py")
    assert "valence: True" in out
    out = run("n567/verify7.py")
    assert "D1 = Jackson-Slater: True" in out


def test_n2_and_n4():
    assert "Result: F = (-q^{1/2};q)_oo G(-q^{1/2}): True" in run("family/prove_n2.py")
    out = run("family/prove_n4.py")
    assert "False" not in out


def test_non_modularity_certificates():
    out = run("family/nonmod.py")
    assert "nonzero (certified)" in out
    assert "not certified" not in out


def run_n7(tmp_path, script, *args, timeout=1800):
    """Run an N = 7 script on a copy, since the scripts write output files."""
    work = tmp_path / "n7"
    shutil.copytree(SCRIPTS / "n7", work, ignore=shutil.ignore_patterns("__pycache__"))
    out = subprocess.run(
        [sys.executable, script, *args],
        cwd=work,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


def test_n7_chain(tmp_path):
    out = run_n7(tmp_path, "chain_check.py", "240")
    assert "ALL OK" in out


def test_n7_finite_identities(tmp_path):
    out = run_n7(tmp_path, "finite_check.py", "25")
    assert "(B1'), (B2'), (F1), (F2) exact for 0 <= n <= 25: True" in out
    assert "exact for L <= 25: True" in out


@pytest.mark.slow
def test_n7_certificates(tmp_path):
    out = run_n7(tmp_path, "certs.py")
    assert "ALL SYMBOLIC CHECKS PASSED" in out
    assert "False" not in out

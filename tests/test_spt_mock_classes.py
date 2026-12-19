"""Proofs of the mock classes of the 5- and 7-dissections of
a(n) = 12 spt(n) + (24n-1) p(n), and of the modular classes of the 13-dissection
(SPT_DISSECTIONS.md, "Mock classes"), and the mock classes of the 13-dissection.

The scripts in scripts/spt_mock/ carry out the proofs: Hickerson-Mortenson
reduction of the double-pole Appell sums, the theta identities that cancel their
mock parts, and the valence formula for the weight-2 remainder. These tests run
them and check their verdicts.
"""

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "spt_mock"


def run(script, timeout=3600):
    out = subprocess.run(
        [sys.executable, str(SCRIPTS / script)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


def test_l5_mock_classes():
    """Classes 5n, 5n+3: the Appell coefficients cancel and the remainder vanishes."""
    out = run("prove5.py")
    assert out.count("multipliers trivial: True") == 2
    assert out.count("vanishes: True") == 2


@pytest.mark.slow
def test_l7_mock_classes():
    """Classes 7n, 7n+2, 7n+6 from the class equations t = 1, 2, 4 (about 9 minutes)."""
    out = run("prove7.py")
    remainders = [ln for ln in out.splitlines() if "remainder:" in ln]
    assert len(remainders) == 3
    assert all("'proved': True" in ln for ln in remainders)
    coefficient_lines = [ln for ln in out.splitlines() if "coefficient terms;" in ln]
    assert all(
        ln.rstrip().endswith("zero") or "(True," in ln for ln in coefficient_lines
    )


def test_l13_modular_classes():
    """Classes 13n+k, k = 2, 3, 5, 7, 9, 10: N_k G_k W_k is a polynomial in E_r."""
    out = run("verify13.py")
    lines = [ln for ln in out.splitlines() if ln.startswith("{")]
    assert len(lines) == 6
    assert all("'proved': True" in ln for ln in lines)


def test_l13_mock_class_equations():
    """Classes 13n + k, k = 0, 1, 4, 8, 11, 12: the six class equations hold, and the
    normal form of each equation's Appell part matches its definition."""
    out = run("l13m_checks.py")
    lines = [ln for ln in out.splitlines() if ln.startswith("t = ")]
    assert len(lines) == 6
    assert all(ln.count("True") == 2 for ln in lines)


@pytest.mark.slow
def test_l13_mock_classes():
    """The full proof on Gamma_H(507), H = {d = 1 mod 39} (about 9 minutes)."""
    out = run("l13m_prove.py")
    euler = next(ln for ln in out.splitlines() if ln.startswith("Euler 13-dissection"))
    assert euler.count("(True,") == 7 and "False" not in euler
    records = [ln for ln in out.splitlines() if ln.startswith("{")]
    assert len(records) == 6
    assert all('"proved": true' in ln for ln in records)

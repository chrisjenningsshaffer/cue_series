"""Certificates for KNOT_TAILS.md: the tail of 8_5 is not modular.

The scripts in scripts/knot_tails/ compute the constants of the real-ray
expansion of Phi(e^-h) and certify them in interval arithmetic. These tests run
them and check what Theorem B and the pretzel results rest on.
"""

import subprocess
import sys
from pathlib import Path

import pytest

from cue_series import QSeries

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "knot_tails"


def run(script, *args):
    out = subprocess.run(
        [sys.executable, str(SCRIPTS / script), *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert out.returncode == 0, out.stderr
    return out.stdout


def poch(n, prec):
    s = QSeries([1], 0, prec)
    for k in range(1, n + 1):
        if k < prec:
            s = s * QSeries([1] + [0] * (k - 1) + [-1], 0, prec)
    return s


def test_phi_85_expansion():
    """Phi(q) = 1 - 2q + q^2 - 2q^4 + 3q^5 - 3q^8 + q^9 + ..., Osburn-Storzer (5.5)."""
    prec = 12
    total = QSeries([], 0, prec)
    for a in range(prec):
        for b in range(prec):
            e = a * a + a + b * b + b
            if e >= prec:
                continue
            term = QSeries([0] * e + [1], 0, prec) * poch(a + b, prec)
            total = total + term / (poch(a, prec) ** 2 * poch(b, prec) ** 2)
    phi = total * poch(prec, prec) ** 2
    assert [phi[n] for n in range(10)] == [1, -2, 1, 0, -2, 3, 0, 0, -3, 1]


def test_d2_exact_from_two_independent_derivations():
    """d_2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 > 0 from both codes."""
    a = run("perturbative.py")
    assert "[6309/85184, 2575/42592, 3819/85184]" in a
    b = run("exact_d2_independent.py")
    assert "d2 - claimed exact = 0 + (0) X + (0) X^2" in b
    assert "d1 - claimed exact = 0 + (0) X + (0) X^2" in b


def test_interval_certificates_for_8_5():
    out = run("certify_85.py")
    assert "certified saddle: True ; d2 > 0: True ; enclosures overlap: True" in out
    assert "-> nonzero: True" in out.split("D(xi) =")[1].splitlines()[0]
    for p in range(7):
        line = next(ln for ln in out.splitlines() if ln.strip().startswith(f"p={p}:"))
        assert line.rstrip().endswith("nonzero: True")


@pytest.mark.parametrize("k, u", [(1, 1), (1, 2), (2, 2)])
def test_pretzel_d2_certified_nonzero(k, u):
    out = run("pretzel_table.py", str(k), str(u))
    d2_line = next(ln for ln in out.splitlines() if ln.strip().startswith("d2 in"))
    assert d2_line.rstrip().endswith("nonzero: True")

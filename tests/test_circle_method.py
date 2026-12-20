"""Checks for CIRCLE_METHOD.md: exact formulas by the circle method.

The scripts in scripts/circle/ check the identities and the transformation laws
behind the results. Some of them write output files next to themselves, so each
test runs on a copy of the scripts in a temporary directory.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "circle"


@pytest.fixture(scope="module")
def scripts(tmp_path_factory):
    dst = tmp_path_factory.mktemp("circle") / "circle"
    shutil.copytree(SCRIPTS, dst, ignore=shutil.ignore_patterns("__pycache__"))
    return dst


def run(scripts, relpath, timeout=600):
    path = scripts / relpath
    out = subprocess.run(
        [sys.executable, path.name],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


def floats_after(text, label):
    """The first number in e-notation after `label`, on each line that has it."""
    found = []
    for line in text.splitlines():
        if label in line:
            tail = line.split(label, 1)[1]
            found += [float(x) for x in re.findall(r"\d\.\d+e[-+]\d+", tail)][:1]
    return found


def test_rank_decomposition(scripts):
    out = run(scripts, "rank_exact/decomposition.py")
    assert "decomposition verified for 0 <= m <= 12, 1 <= n < 400" in out


def test_cesana_family_kloosterman(scripts):
    out = run(scripts, "rank_exact/family/kloosterman_check.py")
    assert "structure failures: 0" in out
    ratio = float(re.search(r"max abs\(K\)/bound = ([\d.]+)", out).group(1))
    assert ratio < 1


def test_overpartition_spt_theorem1(scripts):
    out = run(scripts, "overpartition_spt/identities.py")
    assert "False" not in out
    assert out.count("True") >= 12


def test_g1_weil_representation(scripts):
    out = run(scripts, "overpartition_spt/gaps/g1_weil.py")
    errors = floats_after(out, "max |X - kappa sqrt c S_n(c)| (odd c) =")
    errors += floats_after(out, "max |Y - kappa' sqrt c S_D(16c)| =")
    assert len(errors) >= 2
    assert max(errors) < 1e-10


def test_g1_gamma16(scripts):
    out = run(scripts, "overpartition_spt/gaps/g1_gamma16.py")
    (a,) = floats_after(out, "several g in Gamma_0(16): max")
    assert a < 1e-20
    (b,) = floats_after(out, "max err")[-1:]
    assert b < 1e-10


def test_g2_modularity(scripts):
    out = run(scripts, "overpartition_spt/gaps/g2_check.py")
    assert "False" not in out
    assert "TRUE" in out
    errors = floats_after(out, "err")
    assert len(errors) >= 4
    assert max(errors) < 1e-35


def test_bcc_identities(scripts):
    out = run(scripts, "bcc/data.py")
    assert "False" not in out
    assert out.count(": True") >= 4


def test_bcc_odd_k_law_and_lemma4(scripts):
    out = run(scripts, "bcc/transform_check2.py")
    (c,) = floats_after(out, "max |C_xi C_f + C_g2| =")
    (d,) = floats_after(out, "Dedekind identity max error =")
    assert c < 1e-9 and d < 1e-12


def test_bcc_kloosterman(scripts):
    out = run(scripts, "bcc/kloosterman_check.py")
    assert "failures of K = +-S(A,B;k): 0" in out
    ratio = float(re.search(r"max \|K\|/bound = ([\d.]+)", out).group(1))
    assert ratio < 1


def test_bcc_crt_lemma(scripts):
    out = run(scripts, "bcc/crt_check.py")
    assert "reproduces Lemma B (-7, 5, 29 times inv96): True" in out
    (lifts,) = floats_after(out, "tests, max error")
    (factor,) = floats_after(out, "max deviation from constancy on classes mod k0 =")
    assert lifts < 1e-12 and factor < 1e-9
    ratio = float(re.search(r"k\^\(1/2\)\) = ([\d.]+)", out).group(1))
    assert ratio < 1


def test_bcc_exact_formula_small(scripts):
    path = scripts / "bcc" / "exact_formula.py"
    env = dict(os.environ, NALL="30", KA="10", NOCONV="1")
    out = subprocess.run(
        [sys.executable, path.name],
        cwd=path.parent,
        capture_output=True,
        text=True,
        timeout=600,
        env=env,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    assert "all 1 <= n <= 30" in out.stdout
    assert "all round correctly: True" in out.stdout


# Dyson's rank at every modulus u, the overpartition M2-rank at odd c, and the
# unitary-representation proof both rest on (CIRCLE_METHOD.md sections 4-6).


def test_dyson_rank_representation(scripts):
    out = run(scripts, "rank_composite/rho_check.py")
    assert "failures: 0" in out
    assert not re.search(r"failures: [1-9]", out)


def test_dyson_rank_no_theta_correction(scripts):
    out = run(scripts, "rank_composite/g3_classes.py")
    assert "violations 0" in out
    assert not re.search(r"violations [1-9]", out)
    assert "False" not in out


@pytest.mark.slow
def test_dyson_rank_closed_form(scripts):
    out = run(scripts, "rank_composite/g1_closedform.py")
    assert "support mismatches 0" in out
    assert not re.search(r"(mismatches|violations) [1-9]", out)


def test_m2_rank_weil_embedding(scripts):
    out = run(scripts, "overpartition_rank/shadow_embedding.py")
    assert "all injective: True" in out


def test_m2_rank_realness(scripts):
    out = run(scripts, "overpartition_rank/realness_check.py")
    (diff,) = floats_after(out, "112 cases, max difference")
    assert diff < 1e-12


def test_unitary_kloosterman_sums(scripts):
    out = run(scripts, "unitary_aa/rho_u_plus_sums.py")
    errors = floats_after(out, "|G_k - S_Q(-k)| <=")
    errors += floats_after(out, "T_k(rc.kterm)|/max(1,|T_k|) =")
    assert len(errors) >= 8
    assert max(errors) < 1e-20

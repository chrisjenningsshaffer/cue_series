"""Lemma 2' (transformation law at every cusp, general N) against the q-series.

For odd 2N-periodic psi, (h,k)=1, Re z > 0, tau = (h+iz)/k:
  Psi[psi]/eta (tau) = omega_{h,k} e(-h/24k)/sqrt(2Nk) * F_p(q1) * sum_{0<nu<Nk} psi(nu) e(h nu^2/(4Nk)) M_{k,nu}(z),
  M_{k,nu}(z) = PV int_R exp(pi (1 - 6y^2/N)/(12kz)) sin(pi y (1 - nu/(Nk)))/sin(pi y) dy,
  q1 = e(h'/k) exp(-2pi/(kz)), hh' = -1 mod k, F_p = 1/(q;q)_oo.
Tested at N = 24, 54 (and N = 6 as a control) for cusps with k sharing factors with 2N.
"""

from __future__ import annotations

import os
import sys
from fractions import Fraction
from math import gcd

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family as fam  # noqa: E402

mp.mp.dps = 30


def dedekind(h, k):
    s = Fraction(0)
    for r in range(1, k):
        x = Fraction(h * r, k)
        if x.denominator != 1:
            s += Fraction(r, k) * (x - (x.numerator // x.denominator) - Fraction(1, 2))
    return s


def omega(h, k):
    s = dedekind(h, k)
    return mp.expjpi(mp.mpf(s.numerator) / s.denominator)


def e(x):
    return mp.expj(2 * mp.pi * x)


def lhs(N, psi, tau):
    q = e(tau)
    # Psi = sum_{nu>=1} psi(nu) q^{nu^2/4N}
    s, nu = mp.mpc(0), 1
    while True:
        t = e(tau * nu * nu / (4 * N))
        if abs(t) < mp.mpf(10) ** (-40):
            break
        c = psi.get(nu % (2 * N), 0)
        if c:
            s += c * t
        nu += 1
    # eta = q^{1/24} sum (-1)^n q^{n(3n-1)/2}
    et, n = mp.mpc(0), 0
    while True:
        added = False
        for m in ((n,) if n == 0 else (n, -n)):
            t = q ** (m * (3 * m - 1) // 2) if m * (3 * m - 1) // 2 >= 0 else 0
            if abs(t) > mp.mpf(10) ** (-45):
                added = True
            et += (-1) ** m * t
        if not added and n > 2:
            break
        n += 1
    et *= e(tau / 24)
    return s / et


def Fp(q):
    s, n = mp.mpc(1), 1
    while True:
        t = q**n
        if abs(t) < mp.mpf(10) ** (-45):
            break
        s *= 1 - t
        n += 1
    return 1 / s


def rhs(N, psi, h, k, z):
    hp = next(x for x in range(k) if (h * x + 1) % k == 0) if k > 1 else 0
    V = 1 / (k * z)
    q1 = e(mp.mpf(hp) / k) * mp.exp(-2 * mp.pi / (k * z))
    Nk = N * k
    coeffs = [(nu, psi.get(nu % (2 * N), 0) * e(mp.mpf(h * nu * nu) / (4 * Nk))) for nu in range(1, Nk)]
    coeffs = [(nu, c) for nu, c in coeffs if c != 0]

    def g(y):
        E = mp.exp(mp.pi * (1 - 6 * y * y / N) * V / 12)
        return E * mp.fsum(c * mp.sin(mp.pi * y * (1 - mp.mpf(nu) / Nk)) for nu, c in coeffs) / mp.sin(mp.pi * y)

    nodes = fam.gl01_mp(5)  # 48 nodes on [0,1]
    tot = mp.mpc(0)
    for x, w in nodes:  # [0, 1/2]
        tot += w / 2 * g(x / 2)
    m = 1
    while True:  # folded panels [m-1/2, m+1/2]
        if abs(mp.exp(mp.pi * (1 - 6 * (m - 0.5) ** 2 / N) * V / 12)) < mp.mpf(10) ** (-34):
            break
        for x, w in nodes:
            u = x / 2
            tot += w / 2 * (g(m + u) + g(m - u))
        m += 1
    M = 2 * tot  # even integrand
    return omega(h, k) * e(-mp.mpf(h) / (24 * k)) / mp.sqrt(2 * Nk) * Fp(q1) * M


if __name__ == "__main__":
    lines = ["# transform_check.py output", "", "| N | j | h/k | z | |LHS| | rel. error |", "|---|---|---|---|---|---|"]
    worst = 0
    cusps = [(0, 1), (1, 2), (1, 3), (3, 4), (2, 5), (5, 6), (3, 8), (4, 9), (7, 12)]
    for N, js in ((6, (1,)), (24, (1, 5, 10)), (54, (1, 7, 27))):
        for j in js:
            psi = fam.cesana_psi(j, N)
            for h, k in cusps:
                assert gcd(h, k) == 1
                kz = mp.mpc(0.45, 0.3) if (h + k) % 2 else mp.mpc(0.6, -0.25)
                z = kz / k
                tau = (h + 1j * z) / k
                L = lhs(N, psi, tau)
                R = rhs(N, psi, h, k, z)
                err = abs(L - R) / abs(L)
                worst = max(worst, err)
                lines.append(f"| {N} | {j} | {h}/{k} | {mp.nstr(z, 4)} | {mp.nstr(abs(L), 6)} | {mp.nstr(err, 3)} |")
                print(lines[-1], flush=True)
    lines += ["", f"max relative error: {mp.nstr(worst, 3)}"]
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "transform_output.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(lines[-1])

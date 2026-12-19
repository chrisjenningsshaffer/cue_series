"""Transformation of Psi[psi]/eta at the cusp h/k, and a numerical check.

For psi odd and 12-periodic, Psi(tau) = sum_{n>=1} psi(n) q^{n^2/24}.  With tau = (h + i z)/k,
Re z > 0, gcd(h,k) = 1, h h' = -1 (mod k), the claim (Lemma 2 in RESULTS.md) is

  Psi/eta (tau) = C_{h,k} * F_p(q') * sum_{lambda mod 12k} G_{h,k}(lambda)
                    * PV int_R exp(pi (1 - y^2)/(12 k z)) cot(pi (y - lambda)/(12 k)) dy

  C_{h,k} = i omega_{h,k} e^{-pi i h/(12k)} / (24 k sqrt(12 k)),
  G_{h,k}(lambda) = sum_{nu mod 12k} psi(nu) e((h nu^2 + 2 lambda nu)/(24 k)),
  F_p(q') = 1/(q';q')_oo,  q' = e(h'/k) exp(-2 pi/(k z)),  omega_{h,k} = exp(pi i s(h,k)).

The PV integral is computed as the average of the integrals over R + i delta and R - i delta.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

import mpmath as mp

from decomposition import psi1, psi3


def dedekind_sum(h: int, k: int) -> Fraction:
    s = Fraction(0)
    for r in range(1, k):
        x = Fraction(h * r, k)
        if x.denominator == 1:
            continue
        s += Fraction(r, k) * (x - (x.numerator // x.denominator) - Fraction(1, 2))
    return s


def omega(h: int, k: int):
    return mp.expjpi(fr(dedekind_sum(h, k)))


def hprime(h: int, k: int) -> int:
    """h' with h h' = -1 (mod k)."""
    if k == 1:
        return 0
    return (-pow(h, -1, k)) % k


def fr(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Fraction) else x


def e(x):
    return mp.expjpi(2 * fr(x))


def G(psi, h: int, k: int, lam: int):
    L = 12 * k
    s = mp.mpc(0)
    for nu in range(L):
        c = psi(nu)
        if c:
            s += c * e(Fraction(h * nu * nu + 2 * lam * nu, 24 * k))
    return s


def lhs(psi, tau, nterms=400):
    q = mp.exp(2j * mp.pi * tau)
    s = mp.mpc(0)
    for n in range(1, nterms):
        c = psi(n)
        if c:
            s += c * mp.exp(2j * mp.pi * tau * n * n / 24)
    eta = mp.exp(2j * mp.pi * tau / 24) * mp.qp(q)
    return s / eta


def pv_cot_integral(g, lam, L, delta=mp.mpf("0.5"), R=60):
    def f(y):
        return g(y) * mp.cot(mp.pi * (y - lam) / L)

    up = mp.quad(lambda t: f(t + 1j * delta), mp.linspace(-R, R, 41))
    dn = mp.quad(lambda t: f(t - 1j * delta), mp.linspace(-R, R, 41))
    return (up + dn) / 2


def rhs(psi, h, k, z):
    L = 12 * k
    hp = hprime(h, k)
    qp_ = e(mp.mpf(hp) / k) * mp.exp(-2 * mp.pi / (k * z))
    Fp = 1 / mp.qp(qp_)
    C = 1j * omega(h, k) * mp.expjpi(-mp.mpf(h) / (12 * k)) / (24 * k * mp.sqrt(12 * k))
    g = lambda y: mp.exp(mp.pi * (1 - y * y) / (12 * k * z))
    total = mp.mpc(0)
    for lam in range(1, L // 2 + 1):  # G and cot are odd in lambda: pair lambda with -lambda
        Gl = G(psi, h, k, lam)
        if abs(Gl) < mp.mpf(10) ** (-20):
            continue
        I1 = pv_cot_integral(g, lam, L)
        if lam == L // 2:
            total += Gl * I1
        else:
            I2 = pv_cot_integral(g, -lam, L)
            total += Gl * (I1 - I2)  # G(-lam) = -G(lam)
    return C * Fp * total


if __name__ == "__main__":
    mp.mp.dps = 20
    for name, psi in (("psi1", psi1), ("psi3", psi3)):
        for (h, k, z) in ((0, 1, mp.mpc(0.6, 0.3)), (1, 2, mp.mpc(0.5, -0.2)), (1, 3, mp.mpc(0.4, 0.25)), (2, 5, mp.mpc(0.7, 0.1))):
            assert gcd(h, k) == 1
            tau = (h + 1j * z) / k
            a = lhs(psi, tau)
            b = rhs(psi, h, k, z)
            print(f"{name} h/k={h}/{k} z={mp.nstr(z, 3)}: lhs={mp.nstr(a, 12)} rhs={mp.nstr(b, 12)} |diff|={mp.nstr(abs(a - b), 3)}")


def rhs_sine(psi, h, k, z, delta=mp.mpf("0.5"), R=60):
    """Lemma 2 in the sine-kernel form:
    Psi/eta = omega e^{-pi i h/(12k)}/sqrt(12k) F_p(q') sum_{0<nu<6k} psi(nu) e(h nu^2/(24k)) M_{k,nu}(z),
    M_{k,nu}(z) = PV int exp(pi(1-y^2)/(12kz)) sin(pi y (1 - nu/(6k)))/sin(pi y) dy."""
    hp = hprime(h, k)
    qp_ = e(mp.mpf(hp) / k) * mp.exp(-2 * mp.pi / (k * z))
    Fp = 1 / mp.qp(qp_)
    pref = omega(h, k) * mp.expjpi(-mp.mpf(h) / (12 * k)) / mp.sqrt(12 * k)
    tot = mp.mpc(0)
    for nu in range(1, 6 * k):
        c = psi(nu)
        if not c:
            continue
        f = lambda y: mp.exp(mp.pi * (1 - y * y) / (12 * k * z)) * mp.sin(mp.pi * y * (1 - mp.mpf(nu) / (6 * k))) / mp.sin(mp.pi * y)
        up = mp.quad(lambda t: f(t + 1j * delta), mp.linspace(-R, R, 41))
        dn = mp.quad(lambda t: f(t - 1j * delta), mp.linspace(-R, R, 41))
        tot += c * e(Fraction(h * nu * nu, 24 * k)) * (up + dn) / 2
    return pref * Fp * tot


def check_sine_form():
    mp.mp.dps = 20
    for name, psi in (("psi1", psi1), ("psi3", psi3)):
        for (h, k, z) in ((0, 1, mp.mpc(0.6, 0.3)), (1, 3, mp.mpc(0.4, 0.25)), (3, 7, mp.mpc(0.5, -0.3))):
            a = lhs(psi, (h + 1j * z) / k)
            b = rhs_sine(psi, h, k, z)
            print(f"[sine form] {name} h/k={h}/{k} z={mp.nstr(z, 3)}: |lhs-rhs| = {mp.nstr(abs(a - b), 3)} (|lhs| = {mp.nstr(abs(a), 6)})")

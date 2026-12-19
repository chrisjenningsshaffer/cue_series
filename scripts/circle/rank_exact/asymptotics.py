"""Leading asymptotics of N(m, n) from the k = 1 terms of Theorem 2.

(1) Exact symbolic check.  By Sonine's integral the k = 1 term of Theorem 1 has the expansion
        T_1[alpha_b](nhat) = sum_j kappa_j(b) 2^{j+1/2} Gamma(j+1/2) X^{-j-1/2} I_{j+3/2}(X) * (2pi/sqrt12)/sqrt(24 nhat),
    X = pi sqrt(24 nhat)/6, where K_b(y) = sum_j kappa_j(b) y^{2j} is the k = 1 kernel
    (K_1 = cos(pi y/3)/cos(pi y/2), K_3 = 1/(2 cos(pi y/2))).  With R(D) = 2 pi D^{-3/4} I_{3/2}(pi sqrt(D)/6)
    and eps = 1/sqrt(24 n), each alpha_b(n+e) and p(n') is R(24n)(c0 + c1 eps + O(eps^2)).
    For N(m,n) the c0 terms cancel and the c1 terms add up to pi/2 for every m, i.e.
        N(m, n) = (pi/2) eps p(n) (1 + O(eps)) = (beta/4) p(n) (1 + O(n^{-1/2})),
    which is the fixed-m case of Dousse-Mertens.  Checked here in exact rational arithmetic
    (coefficients of pi) for 0 <= m <= 200.

(2) Numerical check: T_1(m, n) / N(m, n) and N(m, n) / [(beta/4) sech^2(beta m/2) p(n)].
"""

from __future__ import annotations

import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from decomposition import class_data  # noqa: E402

KAPPA0 = {1: Fr(1), 3: Fr(1, 2)}
# kappa_1 * 6/pi in units of pi:  b=1: (5 pi^2/72)(6/pi) = 5pi/12;  b=3: (pi^2/16)(6/pi) = 3pi/8
KAPPA1_6_OVER_PI = {1: Fr(5, 12), 3: Fr(3, 8)}
DELTA = {1: Fr(0), 3: Fr(1, 3)}


def first_order(m: int) -> tuple[Fr, Fr]:
    """(c0, c1/pi) of N(m,n)/R(24n) = c0 + c1 eps + O(eps^2)."""
    c0 = Fr(0)
    c1 = Fr(0)
    for a, s in ((2 * m - 1, 1), (2 * m + 1, -1)):
        b, c, e = class_data(a)
        c0 += s * c * KAPPA0[b]
        c1 += s * c * (KAPPA0[b] * Fr(1, 12) * (24 * e + 24 * DELTA[b]) + KAPPA1_6_OVER_PI[b])
        j = 0
        while 6 * j < a:
            c0 += s * (-1) ** j
            c1 += s * (-1) ** j * Fr(1, 12) * (12 * j * (a - 3 * j) - 1)
            j += 1
    return c0, c1


def check_symbolic(mmax: int = 200) -> None:
    for m in range(mmax + 1):
        c0, c1 = first_order(m)
        # p(n)/R(24n) = 1 - (pi/12) eps + ..., so N/p = c0 + (c1 + c0/12) pi eps; c0 = 0.
        assert c0 == 0 and c1 == Fr(1, 2), (m, c0, c1)
    print(f"k=1 terms: zeroth order cancels and N(m,n)/p(n) = (pi/2) eps + O(eps^2) for 0 <= m <= {mmax}")


def check_kernel_taylor() -> None:
    import mpmath as mp

    mp.mp.dps = 30
    K1 = lambda y: mp.cos(mp.pi * y / 3) / mp.cos(mp.pi * y / 2)
    K3 = lambda y: 1 / (2 * mp.cos(mp.pi * y / 2))
    t1 = mp.taylor(K1, 0, 2)
    t3 = mp.taylor(K3, 0, 2)
    assert abs(t1[2] - 5 * mp.pi**2 / 72) < 1e-25 and abs(t3[2] - mp.pi**2 / 16) < 1e-25
    print("kernel Taylor coefficients kappa_1 = 5 pi^2/72 (b=1), pi^2/16 (b=3) confirmed")


def check_numeric() -> None:
    import mpmath as mp

    from exact_formula import N_terms
    from rank_data import N, p

    mp.mp.dps = 40
    print("\n| m | n | N(m,n) | T_1/N - 1 | N / DM main term | N / [(beta/4) p(n)] |")
    print("|---|---|---|---|---|---|")
    for m in (0, 1, 2, 5):
        for n in (100, 1000, 3000, 5000):
            exact = N(m, n)
            t1 = N_terms(m, n, 1)
            beta = mp.pi / mp.sqrt(6 * n)
            dm = beta / 4 * mp.sech(beta * m / 2) ** 2 * p(n)
            print(f"| {m} | {n} | {mp.nstr(mp.mpf(exact), 8)} | {mp.nstr(t1 / exact - 1, 3)} | {mp.nstr(exact / dm, 8)} | {mp.nstr(exact / (beta / 4 * p(n)), 8)} |")


if __name__ == "__main__":
    check_kernel_taylor()
    check_symbolic()
    check_numeric()


def check_sonine() -> None:
    """int_{-1}^{1} y^{2j} sqrt(1-y^2) I_1(X sqrt(1-y^2)) dy = 2^{j+1/2} Gamma(j+1/2) X^{-j-1/2} I_{j+3/2}(X)."""
    import mpmath as mp

    mp.mp.dps = 30
    for X in (mp.mpf(3), mp.mpf(17.5)):
        for j in range(4):
            lhs = mp.quad(lambda y: y ** (2 * j) * mp.sqrt(1 - y * y) * mp.besseli(1, X * mp.sqrt(1 - y * y)), [-1, 0, 1])
            rhs = 2 ** (j + mp.mpf(1) / 2) * mp.gamma(j + mp.mpf(1) / 2) * X ** (-j - mp.mpf(1) / 2) * mp.besseli(j + mp.mpf(3) / 2, X)
            assert abs(lhs / rhs - 1) < 1e-20, (X, j, lhs, rhs)
    print("Sonine integral identity confirmed (j = 0..3)")


if __name__ == "__main__":
    check_sonine()

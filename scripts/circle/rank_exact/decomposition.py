"""Write N(m, n) through two weight-0 mixed false theta functions.

Let chi_{-4} be the odd character mod 4 and put, for odd psi mod 12,

    Psi[psi](tau) = sum_{n >= 1} psi(n) q^{n^2/24} = (1/2) sum_{n in Z} sgn(n) psi(n) q^{n^2/24},

    psi_1(n) = chi_{-4}(n) [3 does not divide n],   psi_3(n) = chi_{-4}(n/3) [3 | n].

So Psi_1 = q^{1/24}(1 + q - q^2 - q^5 + q^7 + ...) and Psi_3 = q^{3/8}(1 - q^3 + q^9 - ...).
Define alpha_1(n), alpha_3(n) by

    Psi_1 / eta = sum_{n>=0} alpha_1(n) q^n,     Psi_3 / eta = sum_{n>=0} alpha_3(n) q^{n + 1/3}.

Claim (checked here, proved in RESULTS.md): for m >= 0 and n >= 1,

    N(m, n) = sum_{a in {2m-1, 2m+1}} s_a ( c_a alpha_{b(a)}(n + e_a)
                                         + sum_{0 <= j < a/6} (-1)^j p(n + j(a-3j)/2) )

with s_{2m-1} = +1, s_{2m+1} = -1, and, writing a = r + 6t with r in {-1, 1, 3}:

    r = -1:  b = 1, c_a = +(-1)^t / 2,  e_a = (a^2-1)/24
    r = +1:  b = 1, c_a = -(-1)^t / 2,  e_a = (a^2-1)/24
    r =  3:  b = 3, c_a = -(-1)^t,      e_a = (a^2-9)/24
"""

from __future__ import annotations

from rank_data import N, p


def chi4(n: int) -> int:
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def psi1(n: int) -> int:
    return 0 if n % 3 == 0 else chi4(n)


def psi3(n: int) -> int:
    return chi4(n // 3) if n % 3 == 0 else 0


def alpha(b: int, n: int) -> int:
    """alpha_b(n), b in {1, 3}: exact coefficient of Psi_b / eta (shifted to integer exponents)."""
    if n < 0:
        return 0
    psi = psi1 if b == 1 else psi3
    shift = 1 if b == 1 else 9  # Psi_b/eta = q^{(shift-1)/24} * integer series
    s = 0
    j = 1
    while (j * j - shift) // 24 <= n:
        if psi(j):
            s += psi(j) * p(n - (j * j - shift) // 24)
        j += 1
    return s


def class_data(a: int) -> tuple[int, object, int]:
    """(b, c_a, e_a) for an odd integer a >= -1 (c_a returned as a Fraction)."""
    from fractions import Fraction

    r = ((a + 1) % 6) - 1  # in {-1, 1, 3}
    t = (a - r) // 6
    sg = -1 if t % 2 else 1
    if r == -1:
        return 1, Fraction(sg, 2), (a * a - 1) // 24
    if r == 1:
        return 1, Fraction(-sg, 2), (a * a - 1) // 24
    return 3, Fraction(-sg), (a * a - 9) // 24


def finite_part(a: int, n: int) -> int:
    s = 0
    j = 0
    while 6 * j < a:
        s += (-1) ** j * p(n + j * (a - 3 * j) // 2)
        j += 1
    return s


def N_decomposed(m: int, n: int):
    total = 0
    for a, s_a in ((2 * m - 1, 1), (2 * m + 1, -1)):
        b, c, e = class_data(a)
        total += s_a * (c * alpha(b, n + e) + finite_part(a, n))
    return total


def recipe(m: int) -> str:
    parts = []
    for a, s_a in ((2 * m - 1, 1), (2 * m + 1, -1)):
        b, c, e = class_data(a)
        fin = []
        j = 0
        while 6 * j < a:
            fin.append(f"{'+' if j % 2 == 0 else '-'}p(n+{j * (a - 3 * j) // 2})")
            j += 1
        parts.append(f"({'+' if s_a > 0 else '-'})[{c} alpha_{b}(n+{e}) {' '.join(fin)}]")
    return f"N({m},n) = " + " ".join(parts)


if __name__ == "__main__":
    for m in range(0, 13):
        for n in range(1, 400):
            assert N_decomposed(m, n) == N(m, n), (m, n)
    print("decomposition verified for 0 <= m <= 12, 1 <= n < 400")
    for m in (0, 1, 2, 3, 5):
        print(recipe(m))

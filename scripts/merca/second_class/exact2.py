"""Exact 2-adic local supports for the product criterion (replaces the floating-point
cusp.local_classes_bruteforce in criterion.py).

The local Weil representation of D = Z/M, M = 2^f, Q(y) = Qc y^2 / (2M), acts on row
vectors through the words of cusp.sl2_word:
    T^n : w[y] -> w[y] zeta^(n Qc y^2),      S : w[z] -> sum_y w[y] zeta^(-2 Qc y z),
with zeta = exp(2 pi i / 2M).  cusp.apply_word does this in complex floating point and
calls an entry zero when it is below a tolerance.  Here the same words are applied
without normalization in Z[zeta] = Z[x]/(x^M + 1), so every entry is an exact
cyclotomic integer, and each zero test is exact:

  * Z[x]/(x^M + 1) -> Z/N, x -> 2^W, N = 2^(W M) + 1, is a ring homomorphism, since
    (2^W)^M = -1 mod N.  The words are applied in Z/N, so the image of every entry is
    computed exactly.
  * The vector v has entries in {0, 1, -1}.  T multiplies an entry by a power of x, which
    permutes and negates coefficients; S replaces an entry by a sum of M such products.
    After s applications of S every coefficient of every entry has absolute value at
    most M^s <= 2^(W - 2) with W = f s + 2.
  * An element a = sum_{i<M} c_i x^i with |c_i| <= 2^(W - 2) has image
    sum c_i 2^(W i), of absolute value < 2^(W M) < N; it is 0 mod N only if that
    integer is 0, and then every c_i is 0 (balanced digits in base 2^W are unique).
    So a = 0 if and only if its image is 0 mod N.

Every support of v * rho(word) is therefore computed exactly.  The word of the lift of
(a, c) is applied without the sign that sl2_word returns, and rho(-1) maps e_y to a
multiple of e_{-y}, so a computed support is the true one up to y -> -y.  The same holds
for the caching by (c, a mod gcd(c, 2M)): two matrices with the same key differ by T^k on
the left (v is a T-eigenvector: Qc y^2 is constant mod 2M on supp v, asserted below), by
T^b on the right (diagonal), and by Gamma(2M) (scalars, the representation having level
2M), and by the sign.  So local_classes_exact gives the distribution of supports up to
y -> -y.  This is all criterion.py needs: every odd-prime condition there ('pm', 'nz',
'all') is symmetric under y -> -y, so negating the 2-adic set negates the CRT set, and
min_sq minimises y^2.

criterion.py passes Qc = (odd part of m2) mod 2M, while in the coordinate y = x mod M the
local form has the inverse of that coefficient.  The supports do not depend on this
choice: zeta -> zeta^u turns the Qc representation into the u Qc one and fixes the
rational vector v.
"""
from __future__ import annotations

import math
from fractions import Fraction

from cusp import sl2_lift, sl2_word


class Ring:
    """Z/N with N = 2^(W M) + 1 and x = 2^W, a primitive 2M-th root of unity."""

    def __init__(self, M: int, W: int):
        self.M, self.W = M, W
        self.L = W * M
        self.N = (1 << self.L) + 1
        self.mask = (1 << self.L) - 1

    def red(self, a: int) -> int:
        # a = lo + 2^L hi = lo - hi (mod N), for either sign of a
        L, mask = self.L, self.mask
        while (a >> (L + 1)) not in (0, -1):
            a = (a & mask) - (a >> L)
        return a % self.N

    def mono(self, a: int, k: int) -> int:
        """a * x^k."""
        k %= 2 * self.M
        if k >= self.M:
            k -= self.M
            a = -a
        return self.red(a << (self.W * k))


def fft(R: Ring, w: list, root: int) -> list:
    """out[z] = sum_y w[y] x^(root y z) for len(w) = M a power of 2, root odd*2 (order M)."""
    n = len(w)
    if n == 1:
        return list(w)
    even = fft(R, w[0::2], 2 * root)
    odd = fft(R, w[1::2], 2 * root)
    out = [0] * n
    half = n // 2
    for z in range(half):
        t = R.mono(odd[z], root * z)
        out[z] = R.red(even[z] + t)
        out[z + half] = R.red(even[z] - t)
    return out


def apply_word_exact(v: list, word, Qc: int, M: int):
    """Support of v * rho(word), exactly (see the module docstring)."""
    s = sum(1 for op in word if op[0] == 'S')
    f = M.bit_length() - 1
    W = f * s + 2
    R = Ring(M, W)
    w = [R.red(int(x)) for x in v]
    for op in word:
        if op[0] == 'T':
            n = op[1]
            w = [R.mono(w[y], n * Qc * y * y) if w[y] else 0 for y in range(M)]
        else:
            # w[z] = sum_y w[y] x^(-2 Qc y z): a DFT with x^(-2 Qc), of order M
            w = fft(R, w, (-2 * Qc) % (2 * M))
    return frozenset(y for y in range(M) if w[y] % R.N)


def local_classes_exact(M: int, Np: int, Qc: int, v: list):
    """Exact distribution, up to y -> -y, of supports of v*rho(gamma) over primitive (a, c) mod Np = 2M."""
    assert M & (M - 1) == 0 and Np == 2 * M and Qc % 2 == 1
    assert all(x in (0, 1, -1) for x in v)
    supp = [y for y in range(M) if v[y]]
    assert len({(Qc * y * y) % (2 * M) for y in supp}) == 1, "v is not a T-eigenvector"
    out = {}
    total = 0
    cache = {}
    for c in range(Np):
        g = math.gcd(c, Np)
        for a in range(Np):
            if math.gcd(math.gcd(a, c), Np) != 1:
                continue
            total += 1
            key = (c, a % g)
            if key not in cache:
                word, _sign = sl2_word(sl2_lift(a, c, Np))
                cache[key] = apply_word_exact(v, word, Qc, M)
            s = cache[key]
            out[s] = out.get(s, 0) + 1
    return {s: Fraction(n, total) for s, n in out.items()}

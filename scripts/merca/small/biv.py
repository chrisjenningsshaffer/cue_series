"""Exact truncated bivariate Laurent series in x, u (u = q^{R-S}, x = q^S, Q = x u = q^R).

A series is a list of lists c[i][j] = coefficient of x^{i-SH} u^j, for 0 <= i, j <= D(+SH).
Exponents of x down to -SH are allowed (SH = 1 suffices here).  Box truncation
(x-exponent <= D, u-exponent <= D) is consistent with multiplication by power series
in x, u because all factors used have nonnegative exponents.
"""
SH = 1


class Box:
    def __init__(self, D):
        self.D = D
        self.n = D + SH + 1

    def zero(self):
        return [[0] * (self.D + 1) for _ in range(self.n)]

    def add_mono(self, c, ex, eu, coef=1):
        i = ex + SH
        if i < 0:
            raise ValueError("x exponent below -SH")
        if eu < 0:
            raise ValueError("negative u exponent")
        if i < self.n and eu <= self.D:
            c[i][eu] += coef

    def divide(self, c, ex, eu):
        """In place: c <- c / (1 - x^ex u^eu), ex, eu >= 0, not both 0."""
        assert ex >= 0 and eu >= 0 and ex + eu > 0, (ex, eu)
        n, D = self.n, self.D
        for i in range(ex, n):
            row = c[i]
            prev = c[i - ex]
            for j in range(eu, D + 1):
                row[j] += prev[j - eu]

    def multiply_poly(self, c, poly):
        """Return c * poly, poly = dict {(ex,eu): coef} with ex, eu >= 0."""
        out = self.zero()
        n, D = self.n, self.D
        for (ex, eu), k in poly.items():
            assert ex >= 0 and eu >= 0
            for i in range(0, n - ex):
                row = c[i]
                orow = out[i + ex]
                for j in range(0, D + 1 - eu):
                    if row[j]:
                        orow[j + eu] += k * row[j]
        return out

    def add(self, c, d, s=1):
        for i in range(self.n):
            ci, di = c[i], d[i]
            for j in range(self.D + 1):
                ci[j] += s * di[j]

    def equal(self, c, d):
        return all(c[i][j] == d[i][j] for i in range(self.n) for j in range(self.D + 1))

    def negatives(self, c):
        return [(i - SH, j) for i in range(self.n) for j in range(self.D + 1) if c[i][j] < 0]


def B_factors(D):
    """Monomials (ex,eu) of (z;Q)_inf (Q/z;Q)_inf with z = x, Q = xu, up to degree D:
    Q^m z = x^{m+1}u^m (m>=0) and Q^m/z = x^{m-1}u^m (m>=1)."""
    f = []
    for m in range(0, D + 1):
        f.append(('Qz', m, (m + 1, m)))
    for m in range(1, D + 2):
        f.append(('Q/z', m, (m - 1, m)))
    return f


def G_direct(box, k):
    """G_k = -(T_- + T_+) as bivariate series: -sum_{|n|>=k} A_n / B,
    A_n = Q^{n(3n+1)/2}(z^{-3n} - z^{3n+1}) (Wu's normalisation, same tail as Merca's)."""
    c = box.zero()
    D = box.D
    n = k
    while True:
        lo = n * (3 * n - 1) // 2
        if lo > D:
            break
        for nn in (n, -n):
            b = nn * (3 * nn + 1) // 2
            # Q^b z^{-3nn} : x^{b-3nn} u^b ; Q^b z^{3nn+1}: x^{b+3nn+1} u^b
            box.add_mono(c, b - 3 * nn, b, -1) if b <= D else None
            box.add_mono(c, b + 3 * nn + 1, b, +1) if b <= D else None
        n += 1
    for _, _, (ex, eu) in B_factors(D):
        box.divide(c, ex, eu)
    return c

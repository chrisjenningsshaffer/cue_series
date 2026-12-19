"""Small exact Laurent-polynomial / power-series helpers over Z using python-flint.

A Laurent polynomial is a dict-free pair (e, p): value q^e * p(q), p an fmpz_poly.
"""
from functools import lru_cache
from flint import fmpz_poly, fmpq_poly

Q = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


class LP:
    __slots__ = ("e", "p")

    def __init__(self, p, e=0):
        if isinstance(p, int):
            p = fmpz_poly([p])
        self.p = p
        self.e = e
        self._norm()

    def _norm(self):
        if self.p == 0:
            self.e = 0
            return
        c = self.p.coeffs()
        k = 0
        while c[k] == 0:
            k += 1
        if k:
            self.p = fmpz_poly(c[k:])
            self.e += k

    @staticmethod
    def mono(e, c=1):
        return LP(fmpz_poly([c]), e)

    def __add__(self, o):
        if isinstance(o, int):
            o = LP(o)
        if self.p == 0:
            return o
        if o.p == 0:
            return self
        m = min(self.e, o.e)
        a = self.p * fmpz_poly([0] * (self.e - m) + [1]) if self.e > m else self.p
        b = o.p * fmpz_poly([0] * (o.e - m) + [1]) if o.e > m else o.p
        return LP(a + b, m)

    __radd__ = __add__

    def __neg__(self):
        return LP(-self.p, self.e)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, int):
            return LP(self.p * o, self.e)
        if isinstance(o, fmpz_poly):
            return LP(self.p * o, self.e)
        return LP(self.p * o.p, self.e + o.e)

    __rmul__ = __mul__

    def __eq__(self, o):
        if isinstance(o, int):
            o = LP(o)
        d = self - o
        return d.p == 0

    def shift(self, k):
        return LP(self.p, self.e + k)

    def coeffs(self):
        """dict exponent -> coeff"""
        c = self.p.coeffs()
        return {self.e + i: int(v) for i, v in enumerate(c) if v != 0}

    def degree(self):
        return self.e + self.p.degree()

    def __repr__(self):
        return f"q^{self.e}*({self.p})"


@lru_cache(maxsize=None)
def qfac(n):
    """(q;q)_n as fmpz_poly"""
    r = ONE
    for i in range(1, n + 1):
        r = r * (ONE - fmpz_poly([0] * i + [1]))
    return r


@lru_cache(maxsize=None)
def qbin(n, k):
    """Gaussian binomial [n;k]_q as fmpz_poly; 0 if k<0 or k>n or n<0."""
    if n < 0 or k < 0 or k > n:
        return fmpz_poly([0])
    if k == 0 or k == n:
        return ONE
    # Pascal: [n;k] = [n-1;k-1] + q^k [n-1;k]
    return qbin(n - 1, k - 1) + fmpz_poly([0] * k + [1]) * qbin(n - 1, k)


def trunc(p, N):
    """truncate fmpz_poly mod q^N"""
    c = p.coeffs()[:N]
    return fmpz_poly(c) if c else fmpz_poly([0])


def series_inv(p, N):
    """1/p mod q^N for fmpz_poly p with p(0)=+-1"""
    c0 = int(p.coeffs()[0])
    assert c0 in (1, -1)
    # Newton iteration in fmpz
    inv = fmpz_poly([c0])
    prec = 1
    while prec < N:
        prec = min(2 * prec, N)
        e = trunc(p * inv, prec)
        inv = trunc(inv * (fmpz_poly([2]) - e), prec)
    return trunc(inv, N)


def mulN(a, b, N):
    return trunc(a * b, N)


def poch_series(a_exp, step, n, N, sign=1):
    """prod_{i=0}^{n-1} (1 - sign*q^{a+i*step}) truncated at q^N (n may be None for infinite)"""
    r = ONE
    i = 0
    while True:
        if n is not None and i >= n:
            break
        ex = a_exp + i * step
        if ex >= N:
            break
        r = trunc(r * (ONE - sign * fmpz_poly([0] * ex + [1])), N)
        i += 1
    return r


class _Tee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, s):
        for st in self.streams:
            st.write(s)
            st.flush()

    def flush(self):
        for st in self.streams:
            st.flush()


def tee_output(script_file):
    """Duplicate stdout into <script>_output.txt next to the script."""
    import sys, os
    base = os.path.splitext(os.path.abspath(script_file))[0]
    f = open(base + "_output.txt", "w")
    sys.stdout = _Tee(sys.__stdout__, f)
    return f

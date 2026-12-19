"""spt(n), a(n) = 12 spt(n) + (24n-1) p(n), and helpers for dissection fits."""
from fractions import Fraction
from functools import lru_cache
from flint import fmpz_poly, fmpq_mat, fmpq
from cue_series import QSeries
from cue_series.products import etaq
from cue_series.partitions import partition_series


def prod_res(r, m, prec):
    """prod_{n>=0} (1 - q^{mn+r})."""
    s = QSeries([1], 0, prec)
    k = r
    while k < prec:
        s = s * QSeries([1] + [0] * (k - 1) + [-1], 0, prec)
        k += m
    return s


def sigma_series(prec):
    c = [0] * prec
    for d in range(1, prec):
        for m in range(d, prec, d):
            c[m] += d
    return c


def E2(prec, k=1):
    c = sigma_series(prec)
    s = [1] + [-24 * c[n] for n in range(1, prec)]
    return QSeries(s, 0, prec).dilate(k) if k > 1 else QSeries(s, 0, prec)


@lru_cache(None)
def spt_list(N):
    """spt(n), n < N, from Andrews:
    sum spt(n) q^n = P(q) [ sum_{n>=1} n q^n/(1-q^n) + sum_{n!=0} (-1)^n q^{n(3n+1)/2} / (1-q^n)^2 ]."""
    P = partition_series(N)
    c = sigma_series(N)                 # sum n q^n/(1-q^n) = sum sigma(m) q^m
    inner = [0] * N
    for m in range(1, N):
        inner[m] += c[m]
    for n in [x for x in range(-200, 201) if x]:
        e = n * (3 * n + 1) // 2
        if e >= N:
            continue
        sgn = -1 if n % 2 else 1
        # 1/(1-x)^2 with x = q^n: sum (j+1) q^{nj}; for n = -m, x^{-1} = q^m: q^{2m}/(1-q^m)^2 = sum_{j>=2} (j-1) q^{mj}
        m, j0, off = (n, 0, 1) if n > 0 else (-n, 2, -1)
        j = j0
        while e + m * j < N:
            inner[e + m * j] += sgn * (j + off)
            j += 1
    S = P * QSeries(inner, 0, N)
    return [int(S[n]) for n in range(N)]


@lru_cache(None)
def a_list(N):
    p = partition_series(N)
    s = spt_list(N)
    return [12 * s[n] + (24 * n - 1) * int(p[n]) for n in range(N)]


def solve(columns, target, nrows):
    """Find rational x with sum x_i columns[i][:nrows] = target[:nrows]; return (x, residual_ok)."""
    ncol = len(columns)
    M = fmpq_mat(nrows, ncol + 1)
    for i in range(nrows):
        for j in range(ncol):
            M[i, j] = columns[j][i]
        M[i, ncol] = target[i]
    R, rank = M.rref()
    # inconsistent if a pivot lies in the last column
    x = [Fraction(0)] * ncol
    row = 0
    pivots = []
    for i in range(rank):
        # find pivot column
        j = next(j for j in range(ncol + 1) if R[i, j] != 0)
        if j == ncol:
            return None
        pivots.append(j)
        x[j] = Fraction(int(R[i, ncol].p), int(R[i, ncol].q))
    free = ncol - len(pivots)
    return x, free

"""Level-ell double-pole Appell sums and the exact ell-dissection of Andrews' D(q).

A_{b,c}(q) = sum_{m in Z, ell m + c != 0} (-1)^m q^{ell m(3m+1)/2 + b m} / (1 - q^{ell m + c})^2
D(q)       = sum_{n != 0} (-1)^n q^{n(3n+1)/2} / (1 - q^n)^2
(q;q)_inf S(q) = sum_{n>=1} sigma(n) q^n + D(q)       (Andrews; S = sum spt(n) q^n)
"""
import sys

from spt_common import *   # noqa


def appell(b, c, L, prec):
    """A_{b,c}(q) as a QSeries known to O(q^prec)."""
    terms = {}
    m_max = 2
    while L * m_max * (3 * m_max - 1) // 2 - abs(b) * m_max < prec + 50:
        m_max += 1
    for m in range(-m_max, m_max + 1):
        den = L * m + c
        if den == 0:
            continue
        e = L * m * (3 * m + 1) // 2 + b * m
        sg = -1 if m % 2 else 1
        if den > 0:
            j = 0
            while e + den * j < prec:
                terms[e + den * j] = terms.get(e + den * j, 0) + sg * (j + 1)
                j += 1
        else:
            d = -den
            j = 0
            while e + d * (j + 2) < prec:
                terms[e + d * (j + 2)] = terms.get(e + d * (j + 2), 0) + sg * (j + 1)
                j += 1
    v = min(terms) if terms else 0
    v = min(v, 0)
    return QSeries([terms.get(i, 0) for i in range(v, prec)], v, prec)


def qshift(s, k):
    """q^k * s, keeping relative precision."""
    v = s._val
    return QSeries(s.coefficients(v, s.prec), v + k, s.prec + k)


def D_components(L):
    """D_t(Q) = sum (-1)^j c_i Q^{(j(3j+1)/2 + i j - t)/L} A_{3j+i-(L-1)/2, j}(Q), as a list of
    (t, sign*c_i, shift, b, c) with D = sum_t q^t D_t(q^L)."""
    comps = []
    for j in range(L):
        for i in range(2 * L - 1):
            ci = min(i + 1, 2 * L - 1 - i)
            r = j * (3 * j + 1) // 2 + i * j
            t = r % L
            comps.append((t, (-1) ** j * ci, (r - t) // L, 3 * j + i - (L - 1) // 2, j))
    return comps


def D_series(prec):
    s = {}
    n = 1
    for n in [x for x in range(-200, 201) if x]:
        e = n * (3 * n + 1) // 2
        sg = -1 if n % 2 else 1
        if n > 0:
            j = 0
            while e + n * j < prec:
                s[e + n * j] = s.get(e + n * j, 0) + sg * (j + 1); j += 1
        else:
            m = -n; j = 2
            while e + m * j < prec:
                s[e + m * j] = s.get(e + m * j, 0) + sg * (j - 1); j += 1
    return QSeries([s.get(i, 0) for i in range(prec)], 0, prec)


if __name__ == "__main__":
    for L in (5, 7, 13):
        M = 300
        Dq = D_series(L * M + L)
        ok = True
        for t in range(L):
            target = [Dq[L * n + t] for n in range(M)]
            tot = QSeries([0], 0, M)
            for (tt, coef, sh, b, c) in D_components(L):
                if tt != t:
                    continue
                A = appell(b, c, L, M + 5)
                term = qshift(A, sh) * coef
                tot = tot + term
            got = [tot[n] for n in range(M)]
            ok &= got == target
        print(f"L={L}: exact dissection of D into level-L Appell sums verified to q^{M} (in Q): {ok}")

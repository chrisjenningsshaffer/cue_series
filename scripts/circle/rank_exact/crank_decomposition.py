"""Crank analogue (remark in RESULTS.md, not part of the theorem): check that

  M(m, n) = (-1)^m [ gamma(n + m(m-1)/2) + gamma(n + m(m+1)/2) ]
            + sum_{0<=j<(2m-1)/2} (-1)^j p(n + j(2m-1-j)/2) - sum_{0<=j<(2m+1)/2} (-1)^j p(n + j(2m+1-j)/2),

where Phi(tau) = sum_{n>=1} chi_{-4}(n) q^{n^2/8} and Phi/eta = sum gamma(n) q^{n + 1/12}.  Since
Phi = F_{1,2} (Cesana's notation, N = 2), M(m, n) reduces to Cesana's A_{1,2}, which her Theorem 1.1 covers.
"""
from collections import Counter
from rank_data import p
from cue_series.partitions import partitions, crank


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def gamma(n):
    s = 0
    j = 1
    while (j * j - 1) // 8 <= n:
        s += chi4(j) * p(n - (j * j - 1) // 8)
        j += 2
    return s


def M_dec(m, n):
    m = abs(m)
    t = (-1) ** m * (gamma(n + m * (m - 1) // 2) + gamma(n + m * (m + 1) // 2))
    for a, s in ((2 * m - 1, 1), (2 * m + 1, -1)):
        j = 0
        while 2 * j < a:
            t += s * (-1) ** j * p(n + j * (a - j) // 2)
            j += 1
    return t


if __name__ == "__main__":
    for n in range(2, 26):
        c = Counter(crank(l) for l in partitions(n))
        for m in range(-n - 1, n + 2):
            assert M_dec(m, n) == c.get(m, 0), (m, n, M_dec(m, n), c.get(m, 0))
    print("crank decomposition verified for 2 <= n <= 25, all m (n = 1 is the usual exception)")

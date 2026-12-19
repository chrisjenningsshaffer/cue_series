"""Exact values of N(m, n), the number of partitions of n with rank m.

Step 0 of the rank exact-formula project: check the generating function

    sum_n N(m, n) q^n = (1/(q;q)_oo) sum_{k>=1} (-1)^{k-1} q^{k(3k-1)/2 + m k} (1 - q^k)   (m >= 0)

against brute-force rank counts, and provide N(m, n) for large n through the
equivalent finite sum

    N(m, n) = sum_{k>=1} (-1)^{k-1} [ p(n - k(3k-1)/2 - m k) - p(n - k(3k+1)/2 - m k) ].

Run as a script to perform the checks.
"""

from __future__ import annotations

from functools import lru_cache
from collections import Counter

PMAX = 6000


@lru_cache(maxsize=None)
def _ptable(nmax: int) -> tuple[int, ...]:
    """p(0..nmax) by Euler's pentagonal recurrence."""
    p = [0] * (nmax + 1)
    p[0] = 1
    for n in range(1, nmax + 1):
        s = 0
        k = 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > n:
                break
            sign = 1 if k % 2 else -1
            s += sign * p[n - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= n:
                s += sign * p[n - g2]
            k += 1
        p[n] = s
    return tuple(p)


def p(n: int) -> int:
    if n < 0:
        return 0
    return _ptable(max(PMAX, n))[n]


def N(m: int, n: int) -> int:
    """N(m, n) for n >= 1 via the finite pentagonal-type sum (N(-m,n) = N(m,n))."""
    m = abs(m)
    s = 0
    k = 1
    while k * (3 * k - 1) // 2 + m * k <= n:
        sign = 1 if k % 2 else -1
        s += sign * (p(n - k * (3 * k - 1) // 2 - m * k) - p(n - k * (3 * k + 1) // 2 - m * k))
        k += 1
    return s


def brute_rank_counts(n: int) -> Counter:
    from cue_series.partitions import partitions, rank

    return Counter(rank(lam) for lam in partitions(n))


def _check() -> None:
    nmax = 30
    for n in range(1, nmax + 1):
        c = brute_rank_counts(n)
        for m in range(-n - 1, n + 2):
            assert N(m, n) == c.get(m, 0), (m, n, N(m, n), c.get(m, 0))
        assert sum(N(m, n) for m in range(-n, n + 1)) == p(n)
    print(f"generating function for N(m,n) agrees with brute force for 1 <= n <= {nmax}, all m")
    print("boundary: n = 0 is excluded (the series has no constant term; the empty partition is not counted)")
    for m in (0, 1, 2, 5):
        print(f"N({m}, n), n = 1..20:", [N(m, n) for n in range(1, 21)])


if __name__ == "__main__":
    _check()

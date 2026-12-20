"""Partial sums of the (now proved) exact formula for g_beta(n) at denominators not covered in RESULTS.md section 6
(c = 9, 11, 13 and a composite-denominator check), against the exact coefficients of G_beta from its q-series.
Writes exact_more_c_output.md.
"""
import time
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mpm
from mpmath import mp, mpf, mpc
from fast import kth_term_fast, e

KS = [10, 30, 100, 300]


def g_exact(beta, nmax):
    """coefficients of G_beta = P(q) * sum_n (-1)^n q^{n^2}/(1 - zeta q^{2n}), up to q^nmax."""
    z = e(beta)
    # overpartitions pbar(n): (-q;q)/(q;q)
    pb = [mpf(0)] * (nmax + 1); pb[0] = mpf(1)
    # multiply by (1+q^m)/(1-q^m) for m = 1..nmax
    for m in range(1, nmax + 1):
        # 1/(1-q^m)
        for i in range(m, nmax + 1):
            pb[i] += pb[i - m]
        # (1+q^m)
        for i in range(nmax, m - 1, -1):
            pb[i] += pb[i - m]
    A = [mpc(0)] * (nmax + 1)
    A[0] += 1 / (1 - z)
    n = 1
    while n * n <= nmax:
        for sgn in (1, -1):
            # term (-1)^n q^{n^2} / (1 - zeta^{sgn} q^{2 n sgn}); for sgn=-1 rewrite with n -> -n
            if sgn == 1:
                r = 0
                while n * n + 2 * n * r <= nmax:
                    A[n * n + 2 * n * r] += (-1) ** n * z ** r; r += 1
            else:
                # (-1)^n q^{n^2}/(1 - zeta q^{-2n}) = -(-1)^n zeta^{-1} q^{n^2+2n} / (1 - zeta^{-1} q^{2n})
                r = 0
                while n * n + 2 * n + 2 * n * r <= nmax:
                    A[n * n + 2 * n + 2 * n * r] += -(-1) ** n * z ** (-1 - r); r += 1
        n += 1
    return [sum(pb[i] * A[m - i] for i in range(m + 1)) for m in range(nmax + 1)]


def job(args):
    r, c, n = args
    mp.dps = 40
    beta = Fr(r, c)
    ex = g_exact(beta, n)[n]
    s = mpc(0); out = []
    for k in range(1, max(KS) + 1):
        s += kth_term_fast(beta, k, n)
        if k in KS:
            out.append(mpm.nstr(abs(s - ex), 3))
    return (r, c, n, mpm.nstr(ex, 12), out)


if __name__ == "__main__":
    t0 = time.time()
    tasks = [(1, 9, 200), (2, 9, 200), (4, 9, 200), (1, 11, 200), (3, 11, 200), (5, 11, 200), (1, 13, 150), (6, 13, 150), (1, 15, 150), (7, 15, 150)]
    with Pool(10) as p:
        res = p.map(job, tasks)
    lines = ["# exact_more_c.py output\n", f"|S_K - g_beta(n)| for the series of Theorem 4 (GAPS.md), K in {KS}\n",
             "| beta | n | g_beta(n) | " + " | ".join(f"K={K}" for K in KS) + " |", "|---|---|---|" + "---|" * len(KS)]
    for (r, c, n, ex, out) in res:
        lines.append(f"| {r}/{c} | {n} | {ex} | " + " | ".join(out) + " |")
    lines.append(f"\nRun time: {time.time() - t0:.0f} s\n")
    open("exact_more_c_output.md", "w").write("\n".join(lines))
    print("\n".join(lines))

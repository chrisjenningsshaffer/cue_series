"""Numerical evidence for a Weil-type bound (GAPS.md section 2): max over odd k <= KMAX of
|A_{k,lambda}(beta;n)| / sqrt(k * gcd(n,k)) and |A_{k,lambda}(beta;n)| / k^(1/2) d(k), summed over lambda,
where A_{k,lambda} is the Kloosterman sum of Conjecture 4 (closed form of Theorem 2, fast.py).
Writes weil_check_output.md.
"""
import time
from fractions import Fraction as Fr
from math import gcd, sqrt
from multiprocessing import Pool
import mpmath as mpm
from mpmath import mp, mpc
from sympy import divisor_count
from fast import principal_fast, e

KMAX = 1500


def job(args):
    r, c, n = args
    mp.dps = 20
    beta = Fr(r, c)
    worst1 = 0; arg1 = None; worst2 = 0
    for k in range(1, KMAX + 1, 2):
        A = {}
        for h in range(k):
            if gcd(h, k) != 1: continue
            for (m, C) in principal_fast(beta, h, k):
                A[m] = A.get(m, 0) + C * sqrt(2) * e(Fr(-n * h, k))
        for m, v in A.items():
            x = float(abs(v)) / sqrt(k * gcd(n, k))
            if x > worst1: worst1 = x; arg1 = (k, str(m))
            worst2 = max(worst2, float(abs(v)) / (sqrt(k) * int(divisor_count(k))))
    return (r, c, n, worst1, arg1, worst2)


if __name__ == "__main__":
    t0 = time.time()
    tasks = [(1, 3, 1), (1, 3, 100), (1, 3, 1000), (1, 5, 7), (2, 5, 1000), (1, 7, 50), (3, 7, 1000), (1, 9, 10), (2, 11, 300), (4, 13, 77)]
    with Pool(10) as p:
        res = p.map(job, tasks)
    lines = ["# weil_check.py output\n", f"odd k <= {KMAX}; A = sum_h c_lambda(h,k) e(Phi - 1/8 + lambda h'/k - n h/k) (each unimodular-size term)\n",
             "| beta | n | max abs(A)/sqrt(k gcd(n,k)) | at (k, m=abs(lambda)/2) | max abs(A)/(sqrt(k) d(k)) |", "|---|---|---|---|---|"]
    for (r, c, n, w1, a1, w2) in res:
        lines.append(f"| {r}/{c} | {n} | {w1:.3f} | {a1} | {w2:.3f} |")
    lines.append(f"\nRun time: {time.time() - t0:.0f} s\n")
    open("weil_check_output.md", "w").write("\n".join(lines))
    print("\n".join(lines))

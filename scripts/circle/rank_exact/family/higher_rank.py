"""Exact formula for Garvan's higher rank N_T(m, n) at fixed m, T = 27 (Garvan's k = 14), i.e. N = 2T = 54 = 6*3^2.

Generating function (Garvan 1994; Waldherr's notation, T odd):
   sum_n N_T(m,n) q^n = (1/(q)_oo) sum_{k>=1} (-1)^{k-1} q^{k(Tk-1)/2 + |m| k} (1 - q^k).
T = 1 is the crank (N = 2), T = 3 the rank (N = 6).  N = 2T = 6 M^2 forces T = 3 M^2 with M odd: T = 3, 27, 75, ...

Decomposition (m >= 0, c in {2m-1, 2m+1}, s_{2m-1} = +1, s_{2m+1} = -1, chi_c(nu) = (-1)^{(nu-c)/(2T)-1} on nu = c mod 2T):
   N_T(m,n) = sum_c s_c [ alpha_false(psi_c; nhat_c) + alpha_full(chi_c/2; nhat_c) - sum_{-c/2T < i <= 0} (-1)^{i-1} p(n - i(Ti+c)/2) ],
   psi_c = (chi_c(nu) - chi_c(-nu))/2 (odd, 4T-periodic),  nhat_c = n + c^2/(8T) - 1/24.
alpha_false: Theorem F at N = 2T (Cesana's excluded case when T = 3M^2).  alpha_full: Theorem T (unary theta / eta).
For T = 3 the theta piece is a constant (Euler), for T = 27 it is the generating function of partitions into parts
not congruent to 0, +-(T-c)/2 mod T (Jacobi triple product), a weight-0 modular function with poles at cusps.
"""

from __future__ import annotations

import os
import sys
import time
from fractions import Fraction
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family as fam  # noqa: E402

CUTS = [1, 3, 10, 50, 100, 200]


def NT_exact(T, m, n):
    s, k = 0, 1
    while k * (T * k - 1) // 2 + m * k <= n:
        s += (-1) ** (k - 1) * (fam.pp(n - k * (T * k - 1) // 2 - m * k) - fam.pp(n - k * (T * k + 1) // 2 - m * k))
        k += 1
    return s


def chi(T, c):
    d = {}
    for t in range(2):  # nu = c + 2T t mod 4T carries sign (-1)^{t-1}
        d[(c + 2 * T * t) % (4 * T)] = 1 if t == 1 else -1
    return d


def pieces(T, m, n):
    """[(sign, kind, psi, nhat)] and the finite p-part (exact integer)."""
    out, fin = [], 0
    for c, s in ((2 * m - 1, 1), (2 * m + 1, -1)):
        ch = chi(T, c)
        N = 2 * T
        L = 2 * N
        psi_f = {}
        for r in range(L):
            v = Fraction(ch.get(r, 0) - ch.get((-r) % L, 0), 2)
            if v:
                psi_f[r] = v
        psi_t = {r: Fraction(v, 2) for r, v in ch.items()}
        nh = n + Fraction(c * c, 8 * T) - Fraction(1, 24)
        out.append((s, "false", psi_f, nh))
        out.append((s, "full", psi_t, nh))
        i = 0
        while 2 * T * i + c > 0:
            fin -= s * (1 if (i - 1) % 2 == 0 else -1) * fam.pp(n - i * (T * i + c) // 2)
            i -= 1
    return out, fin


def decomposition_check(T, mmax, nmax):
    bad = 0
    for m in range(mmax + 1):
        for n in range(1, nmax + 1):
            pcs, fin = pieces(T, m, n)
            tot = fin + sum(s * fam.exact_coef(2 * T, psi, kind, nh) for s, kind, psi, nh in pcs)
            bad += tot != NT_exact(T, m, n)
    return bad


def job(args):
    T, m, n = args
    pcs, fin = pieces(T, m, n)
    ex = NT_exact(T, m, n)
    tot = {K: fin for K in CUTS}
    piece_err = []
    for s, kind, psi, nh in pcs:
        ps = fam.partial_sums(2 * T, {r: float(v) for r, v in psi.items()}, kind, nh, CUTS)
        exact_piece = fam.exact_coef(2 * T, psi, kind, nh)
        piece_err.append((kind, float(ps[200] - exact_piece)))
        for K in CUTS:
            tot[K] += s * ps[K]
    return dict(T=T, m=m, n=n, exact=ex, err={K: float(tot[K] - ex) for K in CUTS}, piece_err=piece_err)


def full_alone(args):
    N, psi, nh = args
    ex = fam.exact_coef(N, psi, "full", nh)
    ps = fam.partial_sums(N, {r: float(v) for r, v in psi.items()}, "full", nh, CUTS)
    return ex, {K: float(ps[K] - ex) for K in CUTS}


if __name__ == "__main__":
    t0 = time.time()
    lines = ["# higher_rank.py output", ""]
    for T in (3, 27):
        lines.append(f"decomposition check T={T}, 0<=m<=12, 1<=n<=300 (exact integers): mismatches = {decomposition_check(T, 12, 300)}")
    lines.append("")
    # Theorem T alone: theta/eta at N = 54 and the T = 3 control (theta/eta constant, so alpha = 0 for nhat > 0)
    lines.append("## Theorem T alone (unary theta / eta)")
    lines.append("")
    lines.append("| N | c | n | exact | " + " | ".join(f"K={K}" for K in CUTS) + " |")
    lines.append("|" + "---|" * (4 + len(CUTS)))
    fj = []
    for T, c, n in ((3, 1, 5), (3, 1, 100), (27, 1, 10), (27, 1, 200), (27, 5, 100), (27, 13, 300), (27, 25, 50)):
        psi = {r: Fraction(v, 2) for r, v in chi(T, c).items()}
        fj.append((T, c, n, (2 * T, psi, n + Fraction(c * c, 8 * T) - Fraction(1, 24))))
    with Pool(10) as pool:
        res_full = pool.map(full_alone, [x[3] for x in fj])
        res = pool.map(job, [(27, m, n) for m in (0, 1, 2, 5, 13, 14, 20) for n in (1, 10, 50, 150, 300)], chunksize=1)
    for (T, c, n, _), (ex, err) in zip(fj, res_full):
        lines.append(f"| {2 * T} | {c} | {n} | {ex} | " + " | ".join(f"{err[K]:.3g}" for K in CUTS) + " |")
    lines += ["", "## N_27(m, n): all pieces summed over the same k (finite p-part exact)", ""]
    lines.append("| m | n | N_27(m,n) | " + " | ".join(f"K={K}" for K in CUTS) + " | piece errors at K=200 (false, full, false, full) |")
    lines.append("|" + "---|" * (4 + len(CUTS)))
    for r in res:
        lines.append(f"| {r['m']} | {r['n']} | {r['exact']} | " + " | ".join(f"{r['err'][K]:.3g}" for K in CUTS) + " | " + ", ".join(f"{e:.2g}" for _, e in r["piece_err"]) + " |")
    worst = max(abs(r["err"][200]) for r in res)
    lines += ["", f"max |S_200 - N_27(m,n)| = {worst:.4g};  {time.time() - t0:.0f} s"]
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "higher_rank_output.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))

"""Numerics for Zhou's two-variable conjecture (Zhou 2024 Conj. 4 = Zhou 2026 Conj. 1.3).

L^d_{k,n}(z) = [q^n] (-1)^k q^{-k(k+1)/2} / ((z;q)_{d+1} (q/z;q)_d) * sum_{j>=k} (-1)^j q^{j(j+1)/2} z^{-j}(1-z^{2j+1})
             = [q^n] sum_{j>=k} (-1)^{j-k} q^{T_j-T_k} [2j+1]_z / ((qz, q/z; q)_d),
where [2j+1]_z = z^{-j}+...+z^j.  Exact integer arithmetic.

Checks, for each (d,k) and n <= N:
  * support of L in |m| <= n+k, top coefficient 1;
  * positivity of all coefficients with |m| <= n+k  (conjectured for d >= 2);
  * unimodality in m (conjectured for k > 1, d > 3).
Usage: zhou_numerics.py N DMAX KMAX  -> writes zhou_numerics.out
"""
import sys
import time


def series(d, k, N):
    """Return list L[n] = dict m -> coeff, as arrays with offset W."""
    W = N + k + 1  # offset; z-degree range [-W, W]
    size = 2 * W + 1
    A = [[0] * size for _ in range(N + 1)]
    j = k
    while True:
        e = j * (j + 1) // 2 - k * (k + 1) // 2
        if e > N:
            break
        s = 1 if (j - k) % 2 == 0 else -1
        for m in range(-j, j + 1):
            A[e][m + W] += s
        j += 1
    for i in range(1, d + 1):
        # multiply by 1/(1 - q^i z): A[n][m] += A[n-i][m-1]
        for n in range(i, N + 1):
            row, prev = A[n], A[n - i]
            for t in range(1, size):
                row[t] += prev[t - 1]
        # multiply by 1/(1 - q^i / z): A[n][m] += A[n-i][m+1]
        for n in range(i, N + 1):
            row, prev = A[n], A[n - i]
            for t in range(size - 1):
                row[t] += prev[t + 1]
    return A, W


def analyse(d, k, N):
    A, W = series(d, k, N)
    neg = []
    nonpos_in_range = []
    outside = []
    nonuni = []
    for n in range(N + 1):
        row = A[n]
        top = n + k
        for t, c in enumerate(row):
            m = t - W
            if abs(m) > top and c != 0:
                outside.append((n, m, c))
            if c < 0:
                neg.append((n, m, c))
            if abs(m) <= top and c <= 0:
                nonpos_in_range.append((n, m, c))
        seq = [row[m + W] for m in range(-top, top + 1)]
        # unimodal: non-decreasing then non-increasing
        i = 0
        while i + 1 < len(seq) and seq[i] <= seq[i + 1]:
            i += 1
        while i + 1 < len(seq) and seq[i] >= seq[i + 1]:
            i += 1
        if i + 1 < len(seq):
            nonuni.append(n)
        if row[top + W] != 1:
            outside.append((n, 'top', row[top + W]))
    return neg, nonpos_in_range, outside, nonuni


def main():
    N, DMAX, KMAX = (int(a) for a in sys.argv[1:4])
    t0 = time.time()
    out = open('zhou_numerics.out', 'w')
    out.write(f"Zhou two-variable conjecture numerics: n <= {N}, d <= {DMAX}, k <= {KMAX}\n")
    out.write("cols: d k | #neg  first neg | #nonpositive in |m|<=n+k  first few | support/top ok | #nonunimodal n  first few\n")
    for d in range(1, DMAX + 1):
        for k in range(1, KMAX + 1):
            neg, npr, outside, nonuni = analyse(d, k, N)
            out.write(f"d={d} k={k} | {len(neg)} {neg[:3]} | {len(npr)} {npr[:4]} | "
                      f"{'ok' if not outside else outside[:3]} | {len(nonuni)} {nonuni[:8]}\n")
            out.flush()
    out.write(f"time {time.time() - t0:.1f} s\n")


if __name__ == '__main__':
    main()

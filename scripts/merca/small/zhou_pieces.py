"""Target 1, structure checks for Zhou's finite-d conjecture.

Notation (q, z): D_d = (qz, q/z; q)_d,
  h_r(z)  = sum_{j>=r} (-1)^{j-r} q^{T_j} z^{-j},          T_j = j(j+1)/2,
  Pi_r    = h_r - z^2 h_{r+1}   (= q^{T_r} z^{-r} psi_r,  psi_r = 1 - (q^{r+1}/z + q^{r+1} z) theta(q^{r+2}/z)),
  theta(x) = sum_{i>=0} (-1)^i q^{i(i-1)/2} x^i.
Zhou's Lemma 2.3 (an identity of numerators, valid for any denominator):
  sum_{j>=k} (-1)^{j-k} q^{T_j} [2j+1]_z
      = z^{k-1}... see RESULTS.md; checked here as
  sum_{j>=k} (-1)^{j-k} q^{T_j} z^{-j}(1+z+...+z^{2j})
      = (1+...+z^{2k-2}) h_k + (1+z) sum_{r>=k} (-1)^{r-k} z^{2r-1} h_r.

Checks (exact integers, q-degree <= N):
 (a) Lemma 2.3 identity;
 (b) h_r / D_d >= 0  (proved for d >= 2 in RESULTS.md; d = 1 only for r even);
 (c) Pi_r / D_d >= 0 for which (d, r);
 (d) E_k = F_k^{(2)} - [2k+1]_z/((1-qz)(1-q/z)) >= 0  (strict positivity mechanism).
Usage: zhou_pieces.py N RMAX  -> zhou_pieces.out
"""
import sys
import time

N = int(sys.argv[1])
RMAX = int(sys.argv[2])
W = 2 * N + 5
SIZE = 2 * W + 1


def zero():
    return [[0] * SIZE for _ in range(N + 1)]


def div_D(A, d):
    for i in range(1, d + 1):
        for n in range(i, N + 1):
            row, prev = A[n], A[n - i]
            for t in range(1, SIZE):
                row[t] += prev[t - 1]
        for n in range(i, N + 1):
            row, prev = A[n], A[n - i]
            for t in range(SIZE - 1):
                row[t] += prev[t + 1]
    return A


def h(r, shift=0, sign=1, A=None):
    A = A if A is not None else zero()
    j = r
    while j * (j + 1) // 2 <= N:
        A[j * (j + 1) // 2][-j + shift + W] += sign * (-1) ** (j - r)
        j += 1
    return A


def neg(A):
    return [(n, t - W, A[n][t]) for n in range(N + 1) for t in range(SIZE) if A[n][t] < 0]


def main():
    t0 = time.time()
    out = open('zhou_pieces.out', 'w')
    out.write(f"q-degree <= {N}, r,k <= {RMAX}\n")
    # (a) Lemma 2.3
    ok = True
    for k in range(1, RMAX + 1):
        L = zero()
        j = k
        while j * (j + 1) // 2 <= N:
            for s in range(2 * j + 1):
                L[j * (j + 1) // 2][-j + s + W] += (-1) ** (j - k)
            j += 1
        R = zero()
        for s in range(2 * k - 1):
            h(k, shift=s, A=R)
        r = k
        while r * (r + 1) // 2 <= N:
            for s in (2 * r - 1, 2 * r):
                h(r, shift=s, sign=(-1) ** (r - k), A=R)
            r += 1
        ok &= (L == R)
    out.write(f"(a) Lemma 2.3 numerator identity, k <= {RMAX}: {'OK' if ok else 'FAIL'}\n")
    # (b), (c)
    for d in (1, 2, 3):
        for r in range(1, RMAX + 1):
            nb = neg(div_D(h(r), d))
            P = h(r)
            h(r + 1, shift=2, sign=-1, A=P)
            nc = neg(div_D(P, d))
            out.write(f"d={d} r={r}: h_r/D_d #neg={len(nb)} {nb[:2]} | Pi_r/D_d #neg={len(nc)} {nc[:3]}\n")
    # (d)
    for k in range(1, RMAX + 1):
        A = zero()
        j = k
        while j * (j + 1) // 2 - k * (k + 1) // 2 <= N:
            e = j * (j + 1) // 2 - k * (k + 1) // 2
            for m in range(-j, j + 1):
                A[e][m + W] += (-1) ** (j - k)
            j += 1
        div_D(A, 2)
        bad = []
        for n in range(N + 1):
            for m in range(-(n + k), n + k + 1):
                c = sum(1 for t in range(-k, k + 1) if abs(m - t) <= n and (m - t - n) % 2 == 0)
                if A[n][m + W] - c < 0:
                    bad.append((n, m))
        out.write(f"(d) k={k}: E_k #neg={len(bad)} {bad[:3]}\n")
    out.write(f"time {time.time() - t0:.1f} s\n")


if __name__ == '__main__':
    main()

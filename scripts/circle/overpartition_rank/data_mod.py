"""Exact N2bar(a, c; n) (overpartition M_2-rank mod c) for n <= NMAX, via the generating function
O_2(z;q) = (-q)_inf/(q)_inf (1 + 2 sum_{n>=1} (1-z)(1-1/z)(-1)^n q^{n^2+2n}/((1-zq^{2n})(1-q^{2n}/z))),
computed with Laurent polynomials in z reduced mod z^c - 1.  Output: data_mod.json."""
import json, sys

def pbar_list(N):
    pb = [0] * (N + 1); pb[0] = 1
    for k in range(1, N + 1):
        for i in range(k, N + 1): pb[i] += pb[i - k]
        for i in range(N, k - 1, -1): pb[i] += pb[i - k]
    return pb

def m2_mod(c, N, d=2):
    S = [[0] * c for _ in range(N + 1)]
    S[0][0] = 1
    n = 1
    while n * n + d * n <= N:
        base = n * n + d * n; x = d * n; sg = 2 * (-1) ** n
        for t in range((N - base) // x + 1):
            ex = base + x * t
            row = S[ex]
            # sum_{r=0}^{t} z^{2r-t} * (2 - z - 1/z)
            cnt = [0] * c
            for r in range(t + 1):
                cnt[(2 * r - t) % c] += 1
            for j in range(c):
                if cnt[j]:
                    v = sg * cnt[j]
                    row[j] += 2 * v; row[(j + 1) % c] -= v; row[(j - 1) % c] -= v
        n += 1
    pb = pbar_list(N)
    out = [[0] * c for _ in range(N + 1)]
    for i in range(N + 1):
        pi_ = pb[i]
        for j in range(N + 1 - i):
            Sj = S[j]; o = out[i + j]
            for a in range(c):
                if Sj[a]: o[a] += pi_ * Sj[a]
    return pb, out

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    res = {}
    for c in (3, 4, 5, 6, 7):
        pb, out = m2_mod(c, N)
        assert all(sum(out[n]) == pb[n] for n in range(N + 1))
        res[str(c)] = [[str(v) for v in row] for row in out]
    res["pbar"] = [str(v) for v in pb]
    json.dump(res, open("data_mod.json", "w"))
    print("done", N)

"""Target 2: numerics for Ding-Sun Conjecture 7.1 (arXiv:2411.13818v3, p. 42).

Printed form (A):
  Y^A_{k,l} = (-1)^{k-1} ( sum_{j=-k+1}^{k} - sum_{j=-l+1}^{l} ) (-1)^j q^{R j(j+1)/2 + S j} / (q^S, q^{R-S}, q^R; q^R)_inf .
Natural form (C) (window symmetric under the pairing j <-> -j-1 of the exponent e_S(j) = R j(j+1)/2 - S j):
  Y^C_{k,l} = (-1)^{k-1} ( sum_{j=-k}^{k-1} - sum_{j=-l}^{l-1} ) (-1)^j q^{R j(j+1)/2 - S j} / (q^S, q^{R-S}, q^R; q^R)_inf .
(The printed window [-k+1,k] with exponent -Sj is form (C) with S -> R-S.)
For each 1 <= S < R <= RMAX, 1 <= l < k <= KMAX, coefficients q^n, n <= N (exact integers):
  report #negative coefficients, the largest n with a negative coefficient, and the sign pattern of the last 200.
Usage: ds_numerics.py RMAX KMAX N  -> ds_numerics.out
"""
import sys
import time


def recip_full(R, S, N):
    """Coefficients of 1/(q^S, q^{R-S}, q^R; q^R)_inf up to q^N."""
    a = [0] * (N + 1)
    a[0] = 1
    parts = []
    for base in (S, R - S, R):
        p = base
        while p <= N:
            parts.append(p)
            p += R
    for p in parts:
        for n in range(p, N + 1):
            a[n] += a[n - p]
    return a


def numerator(R, S, k, l, sgnS, lo_shift, N):
    """(-1)^{k-1}(sum_{j in W_k} - sum_{j in W_l}) (-1)^j q^{R j(j+1)/2 + sgnS*S*j}.
    W_m = [-m+1, m] if lo_shift == 1 else [-m, m-1].  Returns dict exponent -> coeff (may be negative exps)."""
    def window(m):
        return range(-m + 1, m + 1) if lo_shift == 1 else range(-m, m)
    num = {}
    s0 = (-1) ** (k - 1)
    for m, sg in ((k, 1), (l, -1)):
        for j in window(m):
            e = R * j * (j + 1) // 2 + sgnS * S * j
            num[e] = num.get(e, 0) + s0 * sg * (1 if j % 2 == 0 else -1)
    return {e: c for e, c in num.items() if c}


def series(R, S, k, l, form, N, P):
    sgnS, lo = (1, 1) if form == 'A' else (-1, 0)
    num = numerator(R, S, k, l, sgnS, lo, N)
    emin = min(num) if num else 0
    out = {}
    for n in range(min(emin, 0), N + 1):
        c = 0
        for e, v in num.items():
            if 0 <= n - e < len(P):
                c += v * P[n - e]
        out[n] = c
    return out


def main():
    RMAX, KMAX, N = (int(a) for a in sys.argv[1:4])
    t0 = time.time()
    f = open('ds_numerics.out', 'w')
    f.write(f"Ding-Sun Conj 7.1 numerics: R <= {RMAX}, l < k <= {KMAX}, n <= {N}\n")
    f.write("form R S k l parity(k-l) | #neg | last neg n | signs of last 200 coeffs (+,0,-)\n")
    summary = {}
    for form in ('A', 'C'):
        for R in range(2, RMAX + 1):
            for S in range(1, R):
                P = recip_full(R, S, N + 400)
                for k in range(2, KMAX + 1):
                    for l in range(1, k):
                        s = series(R, S, k, l, form, N, P)
                        negs = [n for n, c in s.items() if c < 0]
                        tail = [s[n] for n in range(N - 199, N + 1)]
                        sp = (sum(c > 0 for c in tail), sum(c == 0 for c in tail), sum(c < 0 for c in tail))
                        par = (k - l) % 2
                        f.write(f"{form} {R} {S} {k} {l} {'odd' if par else 'even'} | {len(negs)} | "
                                f"{max(negs) if negs else '-'} | {sp}\n")
                        key = (form, par)
                        summary.setdefault(key, [0, 0, 0])
                        summary[key][0] += 1
                        summary[key][1] += bool(negs)
                        summary[key][2] += sp[2] > 0
    f.write("\nsummary: (form, k-l parity): [cases, cases with some negative coeff, cases with negatives among last 200]\n")
    for key, v in sorted(summary.items()):
        f.write(f"{key}: {v}\n")
    f.write(f"time {time.time() - t0:.1f} s\n")


if __name__ == '__main__':
    main()

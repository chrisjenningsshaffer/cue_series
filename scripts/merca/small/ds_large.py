"""Target 2: long-range numerics for Ding-Sun Conj. 7.1, k - l even, natural form (C) and printed form (A).

Uses the Jacobi triple product: (q^S, q^{R-S}, q^R; q^R)_inf = sum_j (-1)^j q^{R j(j+1)/2 - S j}
(sparse), and solves full * Y = numerator by the sparse recurrence.  Exact integers.
Also compares with Mao's asymptotic (arXiv:2408.09467, Thm 1.3 (1.4)) for M_k - M_l in form (C):
   [q^N](M_k - M_l) ~ pi (k-l) S N^{-3/2} e^{2 pi sqrt(N/(2R))} / (8 sqrt(2R) sin(pi S/R)).
Usage: ds_large.py N "R,S,k,l;R,S,k,l;..." [lemma]  -> ds_large.out (appends)
"""
import math
import sys
import time

sys.path.insert(0, '.')
from ds_numerics import numerator  # noqa: E402


def solve(R, S, num, N):
    off = -min(0, min(num))  # shift so exponents are >= 0
    full = []
    j = 0
    while True:
        added = False
        for jj in (j, -j - 1):
            e = R * jj * (jj + 1) // 2 - S * jj
            if e <= N + off:
                full.append((e, 1 if jj % 2 == 0 else -1))
                added = True
        if not added:
            break
        j += 1
    full = sorted(x for x in full if x[0] > 0)
    Y = [0] * (N + off + 1)
    for n in range(N + off + 1):
        c = num.get(n - off, 0)
        for e, s in full:
            if e > n:
                break
            c -= s * Y[n - e]
        Y[n] = c
    return Y, off


def main():
    N = int(sys.argv[1])
    cases = [tuple(int(x) for x in c.split(',')) for c in sys.argv[2].split(';')]
    f = open('ds_large.out', 'a')
    for (R, S, k, l) in cases:
        for form in ('C', 'A'):
            t0 = time.time()
            sgn, lo = (-1, 0) if form == 'C' else (1, 1)
            num = numerator(R, S, k, l, sgn, lo, N)
            Y, off = solve(R, S, num, N)
            negs = [n - off for n in range(len(Y)) if Y[n] < 0]
            last = max(negs) if negs else None
            line = f"form {form} R={R} S={S} k={k} l={l} N={N}: #neg={len(negs)} last neg={last}"
            if form == 'C':
                ratios = []
                for n in (N // 4, N // 2, N):
                    main_ = math.pi * (k - l) * S * n ** -1.5 * math.exp(2 * math.pi * math.sqrt(n / (2 * R))) / (
                        8 * math.sqrt(2 * R) * math.sin(math.pi * S / R))
                    ratios.append(f"n={n}: Y/main={Y[n + off] / main_:.4f}")
                line += " | " + ", ".join(ratios)
            line += f" | {time.time() - t0:.1f} s\n"
            f.write(line)
            f.flush()




def check_lemma(N, pairs):
    """Check the asymptotic consequence used in the proof:
    [q^n] P(q)/full ~ -P'(1) Phi(n), Phi(n) = pi n^{-3/2} e^{2 pi sqrt(n/2R)} / (8 sqrt(2R) sin(pi S/R)),
    for P = (-1)^{k-1}(N_k - N_l) in forms C (P'(1) = -S(k-l)) and A (P'(1) = -(R+S)(k-l)), and P = 1 - q^S."""
    f = open('ds_large.out', 'a')
    for (R, S, k, l) in pairs:
        for form, Spp in (('C', S), ('A', R + S)):
            sgn, lo = (-1, 0) if form == 'C' else (1, 1)
            num = numerator(R, S, k, l, sgn, lo, N)
            P1 = sum(c * e for e, c in num.items())
            P0 = sum(num.values())
            Y, off = solve(R, S, num, N)
            out = []
            for n in (N // 16, N // 4, N):
                phi = math.pi * n ** -1.5 * math.exp(2 * math.pi * math.sqrt(n / (2 * R))) / (
                    8 * math.sqrt(2 * R) * math.sin(math.pi * S / R))
                out.append(f"n={n}: Y/(-P'(1)Phi)={Y[n + off] / (-P1 * phi):.4f}")
            pred = -Spp * (k - l) if (k - l) % 2 == 0 else -Spp * (k + l)
            f.write(f"lemma check form {form} R={R} S={S} k={k} l={l}: P(1)={P0}, P'(1)={P1} "
                    f"(predicted {pred}) | " + ", ".join(out) + "\n")
        num = {0: 1, S: -1}
        Y, off = solve(R, S, num, N)
        n = N
        phi = math.pi * n ** -1.5 * math.exp(2 * math.pi * math.sqrt(n / (2 * R))) / (
            8 * math.sqrt(2 * R) * math.sin(math.pi * S / R))
        f.write(f"lemma check P=1-q^S R={R} S={S}: [q^{n}]/(S Phi) = {Y[n + off] / (S * phi):.4f}\n")
        f.flush()


if __name__ == '__main__':
    if len(sys.argv) > 3 and sys.argv[3] == 'lemma':
        check_lemma(int(sys.argv[1]), [tuple(int(x) for x in c.split(',')) for c in sys.argv[2].split(';')])
    else:
        main()

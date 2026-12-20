"""Weil-type bounds for the sums B_k, D_{k,r} of Theorem C (GAPS.md §5, Lemma W).

Lemma W (proved in GAPS.md §5):
  (D) D_{k,r}(n) = (-1)^M sum*_{h mod k} omega_{h,k} e((-n h + m0 h')/k),
      m0 = M(2r+1-3M)/2 in Z, h h' = -1 (mod k).
  (B) the weight W(h) = (-1)^{nu+j} e(3 h nu^2/2k)/sin(pi nu/k) in B_k is periodic in h modulo
      d = gcd(k, 2u), hence B_k(n) = sum_{r mod d} w^(r) sum*_h omega_{h,k} e((-n h + (r k/d) h')/k)
      with sum |w^(r)| <= d / sin(pi/u).
This script checks (D) and (B) exactly in floating point, and records the sizes
max_n |B_k(n)|, |D_{k,r}(n)| against sqrt(k) (Weil scale).

Writes g2_weil_output.txt.
"""

import sys
import math
import cmath
import time
from fractions import Fraction

sys.path.insert(0, '.')
from rc import dedekind_s  # noqa: E402

out = []


def log(s):
    print(s, flush=True)
    out.append(s)


OM = {}


def om(h, k):
    key = (h % k, k)
    if key not in OM:
        OM[key] = cmath.exp(1j * math.pi * float(dedekind_s(h, k)))
    return OM[key]


def ee(x):
    return cmath.exp(2j * math.pi * x)


def nu_j(h, k, M):
    hinv = pow(h, -1, k) if k > 1 else 0
    nu = (hinv * M) % k if k > 1 else 0
    j = (h * nu - M) // k
    assert h * nu - M == j * k
    return nu, j


def D_sum(l, u, k, r, n):
    al = Fraction(l, u)
    kal = k * al
    beta = kal - math.floor(kal)
    if beta < Fraction(1, 6) and beta > 0:
        t, sig = beta, -1
    elif beta > Fraction(5, 6):
        t, sig = 1 - beta, 1
    else:
        return None
    M = t + sig * kal
    assert M.denominator == 1
    M = int(M)
    tot = 0j
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        nu, j = nu_j(h, k, M)
        tot += om(h, k) * ee(-n * h / k) * (-1) ** ((nu + j) % 2) * ee(Fraction(3 * h * nu * nu - (2 * r + 1) * nu, 2 * k))
    return tot, M, t


def andrews(k, n, m):
    tot = 0j
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        hp = (-pow(h, -1, k)) % k if k > 1 else 0
        tot += om(h, k) * ee(Fraction((-n * h + m * hp) % k, k))
    return tot


def B_weight(l, u, k, h):
    al = Fraction(l, u)
    M = int(k * al)
    nu, j = nu_j(h, k, M)
    return (-1) ** ((nu + j) % 2) * ee(Fraction(3 * h * nu * nu, 2 * k)) / math.sin(math.pi * nu / k)


t0 = time.time()
# (D) -------------------------------------------------------------------------
cnt = 0
worst = 0.0
for u in range(2, 31):
    for l in range(1, u):
        if math.gcd(l, u) != 1:
            continue
        for k in range(1, 121):
            for n in (1, 29):
                for r in range(0, 4):
                    res = D_sum(l, u, k, r, n)
                    if res is None:
                        break
                    D, M, t = res
                    if (36 * t * t - 12 * (2 * r + 1) * t + 1) <= 0:
                        break
                    m0 = M * (2 * r + 1 - 3 * M)
                    assert m0 % 2 == 0
                    m0 //= 2
                    rhs = (-1) ** (M % 2) * andrews(k, n, m0)
                    worst = max(worst, abs(D - rhs))
                    cnt += 1
log(f'(D) {cnt} sums D_{{k,r}}(n) (u <= 30, all l, k <= 120, n in {{1, 29}}, all r with delta > 0): '
    f'max |D - (-1)^M A_k(n, m0)| = {worst:.2e}')

# (B) -------------------------------------------------------------------------
cnt = 0
worst_per = 0.0
worst_dec = 0.0
for u in range(2, 31):
    for l in range(1, u):
        if math.gcd(l, u) != 1:
            continue
        for k in range(u, 241, u):
            d = math.gcd(k, 2 * u)
            # periodicity mod d on units
            W = {h: B_weight(l, u, k, h) for h in range(k) if math.gcd(h, k) == 1}
            for h in W:
                h2 = (h + d) % k
                if h2 in W:
                    worst_per = max(worst_per, abs(W[h] - W[h2]))
            # decomposition: W(h) = wt(h' mod d)
            wt = {}
            for h in W:
                hp = (-pow(h, -1, k)) % k
                wt[hp % d] = W[h]
            what = [sum(wt.get(x, 0) * ee(-Fraction(r * x, d)) for x in range(d)) / d for r in range(d)]
            n = 29
            Bk = sum(om(h, k) * ee(-n * h / k) * W[h] for h in W)
            rhs = sum(what[r] * andrews(k, n, r * k // d) for r in range(d))
            worst_dec = max(worst_dec, abs(Bk - rhs))
            cnt += 1
log(f'(B) {cnt} pairs (l/u, k), u <= 30, u | k <= 240: max |W(h) - W(h+d)| = {worst_per:.2e}; '
    f'max |B_k(29) - sum_r w^(r) A_k(29, rk/d)| = {worst_dec:.2e}')

# sizes -------------------------------------------------------------------------
log('')
log('Weil scale: max over n <= 60 of |sum| / (sqrt(k) tau(k)), tau = number of divisors')


def ndiv(k):
    return sum(1 for d in range(1, k + 1) if k % d == 0)


for u in (8, 9, 10, 12):
    mB = mD = 0.0
    argB = argD = None
    for l in range(1, u):
        if math.gcd(l, u) != 1 or 2 * l > u:
            continue
        for k in range(1, 361):
            sc = math.sqrt(k) * ndiv(k)
            for n in range(1, 61, 3):
                if k % u == 0:
                    W = {h: B_weight(l, u, k, h) for h in range(k) if math.gcd(h, k) == 1}
                    Bk = abs(sum(om(h, k) * ee(-n * h / k) * W[h] for h in W)) * math.sin(math.pi / u)
                    if Bk / sc > mB:
                        mB, argB = Bk / sc, (l, k, n)
                else:
                    res = D_sum(l, u, k, 0, n)
                    if res is None:
                        continue
                    if abs(res[0]) / sc > mD:
                        mD, argD = abs(res[0]) / sc, (l, k, n)
    log(f'u = {u:2d}, k <= 360: max |B_k| sin(pi/u)/(sqrt k tau(k)) = {mB:.3f} at (l,k,n) = {argB}; '
        f'max |D_k,0|/(sqrt k tau(k)) = {mD:.3f} at {argD}')

log(f'run time {time.time() - t0:.1f} s')
open('g2_weil_output.txt', 'w').write('\n'.join(out) + '\n')

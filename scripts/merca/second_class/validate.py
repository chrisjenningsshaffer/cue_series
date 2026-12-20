"""Cross-checks between the independent methods.  Output: validate.out

1. Odd-prime local support formula (cusp.local_classes_odd, proved by Gauss sums)
   against brute-force local Weil representations, p^f in {3,9,27,5,25,7}.
2. For every K < KMAX (ntheta >= 2), b in all classes, every even pure-tensor pattern:
   the exact cusp criterion (Z = 0) agrees with the DFS (product found), and Z is a
   nonnegative integer.  Also: every DFS hit is a pure tensor.
3. Transfer theorem: for every K < KMAX2 and every class b, the set of product
   patterns, as functions of u = S/b' (b' the odd root of the class), equals that of b = 1.
"""
import math
import sys
import time

from engine import ntheta, coprime_classes, search_class, period_U, roots_mod
from cusp import local_classes_bruteforce, local_classes_odd
from charlib import pure_tensor_patterns
from criterion import criterion

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
KMAX2 = int(sys.argv[2]) if len(sys.argv) > 2 else 600
out = open('validate.out', 'w')


def say(s):
    print(s, flush=True)
    out.write(s + '\n')


t0 = time.time()
n = bad = 0
for p, f in [(3, 1), (3, 2), (3, 3), (5, 1), (5, 2), (7, 1)]:
    M = p ** f
    for Qc in (2, 4, 8, 10, 14, 22):
        if math.gcd(Qc, p) != 1:
            continue
        for beta in (1, 2):
            for odd in (False, True):
                v = [0] * M
                v[beta % M] = 1
                v[(-beta) % M] = -1 if odd else 1
                n += 1
                if local_classes_bruteforce(M, M, Qc, v) != local_classes_odd(p, f, beta, odd):
                    bad += 1
say(f"1. odd local formula vs brute force: {n} cases, {bad} mismatches ({time.time() - t0:.1f}s)")

t0 = time.time()
n = bad = nh = nonpt = 0
for K in range(2, KMAX):
    if ntheta(K) < 2:
        continue
    H = 2 * period_U(K)
    for b in coprime_classes(K):
        r = search_class(K, b)
        hits = {tuple(sorted(p.items())) for p, _, _ in r['hits']}
        pts = pure_tensor_patterns(K, b, H)
        ptset = {tuple(sorted(p.items())) for _, p in pts}
        for _, psi in pts:
            res = criterion(K, b, psi, H)
            n += 1
            if res is None or (res[1] == 0) != (tuple(sorted(psi.items())) in hits) \
                    or res[1].denominator != 1 or res[1] < 0:
                bad += 1
        for h in hits:
            nh += 1
            nonpt += h not in ptset
say(f"2. K < {KMAX}: {n} pure-tensor patterns, criterion vs DFS disagreements: {bad}; "
    f"DFS hits {nh}, of which not pure tensors: {nonpt} ({time.time() - t0:.1f}s)")

t0 = time.time()
tot = diff = 0
for K in range(2, KMAX2):
    if ntheta(K) < 2:
        continue
    H = 2 * period_U(K)
    base = None
    for b in coprime_classes(K):
        r = search_class(K, b)
        bo = b if math.gcd(b, H) == 1 else b + K
        binv = pow(bo, -1, H)
        ts = set()
        for pat, L, e in r['hits']:
            fu = {}
            for S in roots_mod(K, b, H):
                fu[(S * binv) % H] = pat[S if 2 * S <= H else H - S]
            ts.add(tuple(sorted((u, s * fu[1]) for u, s in fu.items())))
        tot += 1
        if base is None:
            base = ts
        elif ts != base:
            diff += 1
say(f"3. transfer, K < {KMAX2}: {tot} classes, {diff} whose product patterns differ from b=1 "
    f"({time.time() - t0:.1f}s)")
out.close()

"""Inputs of the G3 argument (GAPS.md §3), checked.

(a) The component y = (l/u, 0) = x0 S of the vector-valued form has q-exponents E/(24u^2) with
    E = -(u - 6l)^2 (mod 24u); in particular E != 0 (mod p) for every prime p >= 5 dividing u.
    Checked on the exact holomorphic part (hol_terms) for several u, all l.
(b) Unary theta series: theta_{psi,t}(-1/w) = C sqrt(w) theta_{psibar,1}(w/(4 r^2 t)) for a primitive
    even character psi of conductor r (Shimura), so theta_{psi,t}(tau/24)|S has exponents
    6 m^2/(r^2 t), i.e. E = 144 u^2 m^2/(r^2 t).  Checked numerically: the ratio is constant in w.
(c) For each formerly exceptional u <= 150, the list of Serre-Stark candidates theta_{psi,t}
    (t m^2 = 23 mod 24 on the support, 4 t r^2 | lcm(48u^2, 576)) and the p-adic valuation
    v_p(E) of their S-transforms for p | t0: always odd (hence >= 1).

Writes g3_classes_output.txt.
"""

import sys
import math
import time
from fractions import Fraction

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from vvmf import hol_terms  # noqa: E402

mp.mp.dps = 30
out = []


def log(s):
    print(s, flush=True)
    out.append(s)


t0 = time.time()
log('(a) exponent classes of y = (l/u, 0)')
for u in (8, 9, 10, 12, 35, 46, 95):
    bad = 0
    nexp = 0
    for l in range(1, u):
        if math.gcd(l, u) != 1:
            continue
        T = hol_terms(Fraction(l, u), Fraction(0), Fraction(3))
        for E in T:
            EE = E * 24 * u * u
            assert EE.denominator == 1
            nexp += 1
            if (int(EE) + (u - 6 * l) ** 2) % (24 * u) != 0:
                bad += 1
    ps = [p for p in range(5, u + 1) if u % p == 0 and all(p % q for q in range(2, p))]
    nz = all((36 * l * l) % p for p in ps for l in range(1, u) if math.gcd(l, u) == 1)
    log(f'    u = {u:3d}: {nexp} exponents checked, violations {bad}; -36 l^2 != 0 mod p for p in {ps}: {nz}')

log('(b) S-transform of unary theta series (Shimura)')


def chi(m, r, kind):
    if kind == '12':
        return {1: 1, 5: -1, 7: -1, 11: 1}.get(m % 12, 0)
    if kind == '24':  # (24/m) = (2/m) (12/m)... realised as the even primitive character mod 24
        if math.gcd(m, 24) != 1:
            return 0
        two = 1 if m % 8 in (1, 7) else -1
        return two * chi(m, 12, '12')
    if kind == '60':  # (12/.) times the quadratic character mod 5 (even, conductor 60)
        if math.gcd(m, 60) != 1:
            return 0
        five = 1 if m % 5 in (1, 4) else -1
        return five * chi(m, 12, '12')


def theta_psi(w, t, r, kind):
    s = mp.mpc(0)
    for m in range(1, 3000):
        c = chi(m, r, kind)
        if c:
            term = c * mp.expj(2 * mp.pi * t * m * m * w)
            s += term
            if abs(term) < mp.mpf(10) ** -35:
                break
    return s


for (t, r, kind) in [(23, 12, '12'), (23, 24, '24'), (23, 60, '60'), (47, 12, '12')]:
    ratios = []
    for w0 in (mp.mpc(0.11, 0.9), mp.mpc(-0.2, 1.3), mp.mpc(0.31, 0.7)):
        w = 4 * r * r * t * w0
        lhs = theta_psi(-1 / w, t, r, kind)
        rhs = mp.sqrt(w) * theta_psi(w / (4 * r * r * t), 1, r, kind)
        ratios.append(lhs / rhs)
    spread = max(abs(x - ratios[0]) for x in ratios)
    log(f'    t = {t}, r = {r} ({kind}): ratio theta(-1/w)/(sqrt(w) theta_1(w/(4 r^2 t))) = '
        f'{mp.nstr(ratios[0], 8)}, spread over 3 w: {mp.nstr(spread, 3)}')

log('(c) candidates at the formerly exceptional u <= 150')


def primes(n):
    return [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, int(p ** .5) + 1))]


def exceptional(u):
    big = [p for p in primes(u) if p >= 5]
    from itertools import combinations
    for k in range(1, len(big) + 1):
        for c in combinations(big, k):
            if math.prod(c) % 24 == 23:
                return True
    return False


for u in range(6, 151):
    if not exceptional(u) or len(primes(u)) == 1 and primes(u)[0] == u:
        continue
    N = math.lcm(48 * u * u, 576)
    cands = 0
    vals = set()
    for t in range(1, N // 4 + 1):
        if (N // 4) % t:
            continue
        # squarefree part
        t0_ = t
        for p in range(2, int(t ** .5) + 1):
            while t0_ % (p * p) == 0:
                t0_ //= p * p
        if t0_ % 24 != 23:
            continue
        for r in range(1, int(math.isqrt(N // (4 * t))) + 1):
            if (N // (4 * t)) % (r * r) or r % 12:
                continue
            cands += 1
            for p in primes(t0_):
                vu = 0
                x = u
                while x % p == 0:
                    x //= p
                    vu += 1
                vt = 0
                x = t
                while x % p == 0:
                    x //= p
                    vt += 1
                vr = 0
                x = r
                while x % p == 0:
                    x //= p
                    vr += 1
                vals.add(2 * vu - 2 * vr - vt)
    log(f'    u = {u:3d}: (t, r) pairs allowed by level and exponents: {cands}; '
        f'v_p(E) - 2 v_p(m) for p | t0 takes the values {sorted(vals)}')

log(f'run time {time.time() - t0:.1f} s')
open('g3_classes_output.txt', 'w').write('\n'.join(out) + '\n')

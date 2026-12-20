"""T_k^vec = T_k algebraically (GAPS.md §1.6): checks of Lemma PP and of the closed-form identity.

Lemma PP (principal part of fhat_{(a,b)}, 0 <= a < 1, b real, b not in Z if a = 0), with
delta(t, r) = (36 t^2 - 12(2r+1) t + 1)/24:
  a = 0          : q^{-1/24} / (2 i sin(pi b))
  0 < a < 1/6    : sum_{r: delta(a,r) > 0}   -e((2r+1) b/2 - 3ab/2) q^{-delta(a,r)}
  a = 1/6        : constant  -(1/2) e(b/2 - 3ab/2)
  1/6 < a < 5/6  : nothing
  a = 5/6        : constant  -(1/2) e(5b/2 - 3ab/2)
  5/6 < a < 1    : sum_{r: delta(1-a,r) > 0} -e((5-2r) b/2 - 3ab/2) q^{-delta(1-a,r)}

(a) Lemma PP against the exact q-expansion hol_terms (vvmf.py) on X_u for u up to 120
    (u >= 35 has r = 1 terms, u >= 60 r = 2, u >= 85 r = 3).
(b) The closed-form coefficient at the cusp h/k,
      c_A = 2 i s e(h/24k) psi(g)^{-1} eps_ell e^{pi i/4} c_y(m) e(-m d/k) / omega_{h,k}
    with c_y(m) from Lemma PP (no q-series), against Theorem A (rc.principal_parts_data and its
    constant term): u in {8, 9, 10, 12, 15, 18, 35, 46, 60, 90, 120}, all l, all h/k with k <= KMAX.
    Also checks the Dedekind-sum cancellation psi(g)^{-1} e(h/24k)/omega_{h,k} = e(1/8 - d/24k).
(c) T_k^vec(n) (from hol_terms) against T_k(n) for u = 46, 90 (cusps with r >= 1), k <= 30.

usage: g1_closedform.py [KMAX]     Writes g1_closedform_output.txt.
"""

import sys
import math
import time
from fractions import Fraction

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from vvmf import hol_terms, points, rho_entry, act, reduce_point, psi_eta, e, fr2mp  # noqa: E402
from rc import principal_parts_data, dedekind_s, kterm  # noqa: E402

mp.mp.dps = 40
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120
out = []


def log(s):
    print(s, flush=True)
    out.append(s)


def delta(t, r):
    return (36 * t * t - 12 * (2 * r + 1) * t + 1) / 24


def lemma_pp(a: Fraction, b: Fraction):
    """[(m, c)] with m <= 0, c an mpc, from Lemma PP."""
    if a == 0:
        return [(Fraction(-1, 24), 1 / (2j * mp.sin(mp.pi * fr2mp(b))))]
    res = []
    if a < Fraction(1, 6):
        r = 0
        while delta(a, r) > 0:
            res.append((-delta(a, r), -e(fr2mp((2 * r + 1) * b / 2 - 3 * a * b / 2))))
            r += 1
    elif a == Fraction(1, 6):
        res.append((Fraction(0), -e(fr2mp(b / 2 - 3 * a * b / 2)) / 2))
    elif a == Fraction(5, 6):
        res.append((Fraction(0), -e(fr2mp(5 * b / 2 - 3 * a * b / 2)) / 2))
    elif a > Fraction(5, 6):
        t = 1 - a
        r = 0
        while delta(t, r) > 0:
            res.append((-delta(t, r), -e(fr2mp((5 - 2 * r) * b / 2 - 3 * a * b / 2))))
            r += 1
    return res


t0 = time.time()
# (a) ---------------------------------------------------------------------------
log('(a) Lemma PP against the exact holomorphic q-expansion')
for u in (7, 12, 35, 46, 60, 90, 120):
    pts = points(u)
    if len(pts) > 400:
        pts = pts[::max(1, len(pts) // 400)]
    worst = 0
    bad = 0
    maxr = 0
    for (a, b) in pts:
        H = {E: c for E, c in hol_terms(a, b, Fraction(1, 10 ** 6)).items() if E <= 0}
        L = dict(lemma_pp(a, b))
        maxr = max(maxr, len(L))
        if set(H) != set(L):
            bad += 1
            continue
        for E in H:
            worst = max(worst, abs(H[E] - L[E]))
    log(f'    u = {u:3d}: {len(pts)} points; support mismatches {bad}; max coefficient deviation '
        f'{mp.nstr(worst, 3)}; max number of polar terms {maxr}')

# (b) ---------------------------------------------------------------------------
log('')
log(f'(b) closed-form c_A (Lemma PP + Prop. 1.3) against Theorem A, all cusps k <= {KMAX}')


def gamma(h, k):
    d = 0 if k == 1 else pow(h, -1, k)
    B = (h * d - 1) // k
    return (h, B, k, d)


def thmA(l, u, h, k):
    s = mp.sin(mp.pi * l / u)
    D = {}
    for A, ph, nus, dd in principal_parts_data(l, u, h, k):
        c = fr2mp(A) * s * e(fr2mp(ph % 1))
        if nus is not None:
            c /= mp.sin(mp.pi * nus / k)
        D[dd] = D.get(dd, 0) + c
    al = Fraction(l, u)
    beta = k * al - math.floor(k * al)
    if beta in (Fraction(1, 6), Fraction(5, 6)):
        sg = -1 if beta == Fraction(1, 6) else 1
        M = int(Fraction(1, 6) + sg * k * al)
        nu = (pow(h, -1, k) * M) % k if k > 1 else 0
        j = (h * nu - M) // k
        D[Fraction(0)] = -sg * s * (-1) ** ((nu + j) % 2) * e(Fraction(3 * h * nu * nu - nu, 2 * k))
    return D


for u in (8, 9, 10, 12, 15, 18, 35, 46, 60, 90, 120):
    worst = 0
    worst_ded = 0
    ncusp = nterm = nsupp = 0
    multi = 0
    kmax = KMAX if u <= 46 else KMAX // 2
    for l in range(1, (u + 1) // 2):
        if math.gcd(l, u) != 1:
            continue
        s = mp.sin(mp.pi * l / u)
        x0 = (Fraction(0), Fraction(l, u))
        for k in range(1, kmax + 1):
            for h in range(k):
                if math.gcd(h, k) != 1:
                    continue
                ncusp += 1
                g = gamma(h, k)
                d = g[3]
                a1, b1 = act(x0, g)
                a0, b0, t_ell = reduce_point(a1, b1)
                psi = psi_eta(g)
                om = fr2mp(dedekind_s(h, k)) / 2
                ded = (Fraction(h, 24 * k) - psi - dedekind_s(h, k) / 2 - Fraction(1, 8) + Fraction(d, 24 * k)) % 1
                worst_ded = max(worst_ded, min(ded, 1 - ded))
                V = {}
                for m, c in lemma_pp(a0, b0):
                    cA = (2j * s * e(fr2mp(Fraction(h, 24 * k) - psi + t_ell)) * mp.expj(mp.pi / 4) * c
                          * e(-fr2mp(m) * d / k) * e(-om))
                    V[-m] = V.get(-m, 0) + cA
                A = thmA(l, u, h, k)
                if len(A) > 1:
                    multi += 1
                if set(V) != set(A):
                    nsupp += 1
                    continue
                for dd in V:
                    nterm += 1
                    worst = max(worst, abs(V[dd] - A[dd]))
    log(f'    u = {u:3d}: {ncusp} cusps (k <= {kmax}), {nterm} terms, {multi} cusps with >= 2 terms; '
        f'support mismatches {nsupp}; max |c_closed - c_ThmA| = {mp.nstr(worst, 3)}; '
        f'Dedekind identity violations {worst_ded}')

# (c) ---------------------------------------------------------------------------
log('')
log('(c) T_k^vec(n) (from hol_terms) against T_k(n), u = 46, 90, k <= 30')
PPC = {}
for u in (46, 90):
    worst = 0
    cnt = 0
    for l in [1, 7] if u == 46 else [1, 7, 13]:
        s = mp.sin(mp.pi * l / u)
        for n in (1, 30):
            nu = mp.mpf(24 * n - 1) / 24
            for k in range(1, 31):
                tot = mp.mpc(0)
                for h in range(k):
                    if math.gcd(h, k) != 1:
                        continue
                    g = gamma(h, k)
                    y, t = rho_entry((Fraction(0), Fraction(l, u)), g)
                    if y not in PPC:
                        PPC[y] = [(E, c) for E, c in hol_terms(*y, Fraction(1, 10 ** 6)).items() if E < 0]
                    for m, c in PPC[y]:
                        am = -fr2mp(m)
                        X = 4 * mp.pi * mp.sqrt(am * nu) / k
                        tot += (e(fr2mp(t)) * c * e(-fr2mp(m) * g[3] / k) * e(-nu * h / k) * (am / nu) ** 0.25
                                * mp.sqrt(2 / (mp.pi * X)) * mp.sinh(X))
                Tv = 2j * s * (2 * mp.pi / k) * mp.expj(mp.pi / 4) * tot
                re, im = kterm(l, u, n, k, mp)
                worst = max(worst, abs(Tv - mp.mpc(re, im)) / max(1, abs(mp.mpc(re, im))))
                cnt += 1
    log(f'    u = {u}: {cnt} terms: max |T_vec - T_k|/max(1,|T_k|) = {mp.nstr(worst, 3)}')

log(f'run time {time.time() - t0:.1f} s')
open('g1_closedform_output.txt', 'w').write('\n'.join(out) + '\n')

"""Identification of Theorem A / Theorem C data with the vector-valued form (GAPS.md §1.4, §4).

For x0 = (0, l/u) and each cusp h/k pick g = [[h, beta], [k, delta]] in SL2(Z).  The vector-valued
law gives  F_{x0}(g tau') = e(t) (k tau' + delta)^{1/2} F_y(tau'),  y = r(x0 g), and with
tau = (h + i z)/k one has k tau' + delta = i/z.  Hence the principal part of R(zeta; q) at h/k is

   c_A = 2 i s e(h/24k) e(t) e^{pi i/4} c_y(m) e(-m delta/k) / omega_{h,k},  delta_A = -m,

for every term c_y(m) q^m (m < 0) of the principal part of F_y, and the constant term likewise.
(a) compares this with rc.principal_parts_data (Theorem A, derived by Poisson summation) and with
    Theorem A's constant term c0;
(b) compares the circle-method k-term built from the vector-valued data,

   T_k^vec(n) = 2 i s (2 pi/k) e^{pi i/4} sum_h sum_{(m,c)} e(t) c e(-m delta/k) e(-nu h/k)
                (|m|/nu)^{1/4} I_{1/2}(4 pi sqrt(|m| nu)/k),     nu = n - 1/24,

    with rc.kterm (Theorem C's T_k(n)).
(c) checks that the result does not depend on the choice of delta (replace delta by delta + k).

usage: g1_identify.py [KMAX]   Writes g1_identify_output.txt.
"""

import sys
import math
import time
from fractions import Fraction

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from vvmf import principal_part, rho_entry, e, fr2mp  # noqa: E402
from rc import principal_parts_data, dedekind_s, kterm  # noqa: E402

mp.mp.dps = 30
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
NLIST = [1, 7, 50, 300]
out = []


def log(s):
    print(s, flush=True)
    out.append(s)


PPC = {}


def pp(y):
    if y not in PPC:
        PPC[y] = principal_part(*y)
    return PPC[y]


def gamma(h, k, shift=0):
    if k == 1:
        d = 0
    else:
        d = pow(h, -1, k)
    d += shift * k
    beta = (h * d - 1) // k
    assert h * d - beta * k == 1
    return (h, beta, k, d)


def vec_data(l, u, h, k, shift=0):
    """[(delta_A, c_A)] from the vector-valued form, including m = 0 (constant term)."""
    g = gamma(h, k, shift)
    x0 = (Fraction(0), Fraction(l, u))
    y, t = rho_entry(x0, g)
    s = mp.sin(mp.pi * l / u)
    sd = dedekind_s(h, k)
    om = mp.expj(mp.pi * fr2mp(sd))
    res = []
    for m, c in pp(y):
        cA = 2j * s * e(mp.mpf(h) / (24 * k)) * e(fr2mp(t)) * mp.expj(mp.pi / 4) * c * e(-fr2mp(m) * g[3] / k) / om
        res.append((-m, cA))
    return res


def thmA_data(l, u, h, k):
    """Theorem A: principal part [(delta, c)] and the constant term c0 (as delta = 0)."""
    s = mp.sin(mp.pi * l / u)
    res = []
    for A, ph, nus, d in principal_parts_data(l, u, h, k):
        ph = ph % 1
        c = fr2mp(A) * s * e(fr2mp(ph))
        if nus is not None:
            c /= mp.sin(mp.pi * nus / k)
        res.append((d, c))
    alpha = Fraction(l, u)
    kal = k * alpha
    beta = kal - math.floor(kal)
    if beta in (Fraction(1, 6), Fraction(5, 6)):
        sigma = -1 if beta == Fraction(1, 6) else 1
        M = Fraction(1, 6) + sigma * kal
        assert M.denominator == 1
        M = int(M)
        nu = (pow(h, -1, k) * M) % k if k > 1 else 0
        j = (h * nu - M) // k
        c0 = -sigma * s * (-1) ** ((nu + j) % 2) * e(Fraction(3 * h * nu * nu - nu, 2 * k))
        res.append((Fraction(0), c0))
    return res


t0 = time.time()
for u in (8, 9, 10, 12):
    ls = [l for l in range(1, u) if math.gcd(l, u) == 1 and 2 * l < u]
    worstA = 0
    ncusp = 0
    nterms = 0
    nconst = 0
    worstshift = 0
    for l in ls:
        for k in range(1, KMAX + 1):
            for h in range(k):
                if math.gcd(h, k) != 1:
                    continue
                ncusp += 1
                V = sorted(vec_data(l, u, h, k), key=lambda t: (t[0], float(mp.re(t[1]))))
                A = sorted(thmA_data(l, u, h, k), key=lambda t: (t[0], float(mp.re(t[1]))))
                # merge equal deltas (sum coefficients)
                def merge(L):
                    D = {}
                    for d, c in L:
                        D[d] = D.get(d, 0) + c
                    return {d: c for d, c in D.items() if abs(c) > 1e-20}
                Vm, Am = merge(V), merge(A)
                if set(Vm) != set(Am):
                    worstA = max(worstA, 1e9)
                    log(f'  MISMATCH support u={u} l={l} h/k={h}/{k}: {sorted(Vm)} vs {sorted(Am)}')
                    continue
                for d in Vm:
                    worstA = max(worstA, abs(Vm[d] - Am[d]))
                    nterms += 1
                    if d == 0:
                        nconst += 1
                if k <= 12:
                    V2 = dict((d, c) for d, c in vec_data(l, u, h, k, shift=1))
                    for d in Vm:
                        worstshift = max(worstshift, abs(V2.get(d, 0) - Vm[d]) if d in V2 else abs(Vm[d]))
    log(f'u = {u}: l in {ls}; {ncusp} cusps h/k, k <= {KMAX}; {nterms} principal-part terms '
        f'({nconst} constant terms): max |c_vec - c_ThmA| = {mp.nstr(worstA, 3)}; '
        f'delta -> delta + k changes nothing (k <= 12): {mp.nstr(worstshift, 3)}')

# (b) k-terms ----------------------------------------------------------------
log('')
log('(b) T_k^vec(n) against Theorem C T_k(n) (rc.kterm, 30 digits)')
for u in (8, 9, 10, 12):
    ls = [l for l in range(1, u) if math.gcd(l, u) == 1 and 2 * l < u]
    worst = 0
    cnt = 0
    for l in ls:
        s = mp.sin(mp.pi * l / u)
        for n in NLIST:
            nu = mp.mpf(24 * n - 1) / 24
            for k in range(1, KMAX + 1):
                tot = mp.mpc(0)
                for h in range(k):
                    if math.gcd(h, k) != 1:
                        continue
                    g = gamma(h, k)
                    y, t = rho_entry((Fraction(0), Fraction(l, u)), g)
                    for m, c in pp(y):
                        if m >= 0:
                            continue
                        am = -fr2mp(m)
                        X = 4 * mp.pi * mp.sqrt(am * nu) / k
                        I12 = mp.sqrt(2 / (mp.pi * X)) * mp.sinh(X)
                        tot += e(fr2mp(t)) * c * e(-fr2mp(m) * g[3] / k) * e(-nu * h / k) * (am / nu) ** 0.25 * I12
                Tv = 2j * s * (2 * mp.pi / k) * mp.expj(mp.pi / 4) * tot
                re, im = kterm(l, u, n, k, mp)
                err = abs(Tv - mp.mpc(re, im)) / max(1, abs(mp.mpc(re, im)))
                worst = max(worst, err)
                cnt += 1
    log(f'u = {u}: {cnt} pairs (l, n, k), n in {NLIST}, k <= {KMAX}: max |T_vec - T_k|/max(1,|T_k|) = {mp.nstr(worst, 3)}')

log(f'run time {time.time() - t0:.1f} s')
open('g1_identify_output.txt', 'w').write('\n'.join(out) + '\n')

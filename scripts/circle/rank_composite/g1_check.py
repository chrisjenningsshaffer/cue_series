"""G1 numerical checks (GAPS.md §1).

(1) Zwegers' transformation laws for Ahat_3 (as quoted in Bringmann, Res. Math. Sci. 5 (2018),
    Thm 2.4): elliptic (2.9) and modular (2.10), at random points.
(2) Holomorphic part: Phi(alpha; tau) - q^{-1/24} R(zeta; q)/(zeta^{1/2} - zeta^{-1/2}) is the
    nonholomorphic completion term and tends to 0 as Im tau -> oo.
(3) The vector-valued law  fhat_x(g tau) = psi(g)^{-1} (c tau + d)^{1/2} phase * fhat_{r(x g)}(tau)
    for u = 8, 9, 10, 12 (and 6, 46 as extra), several x, several g, several tau.

Writes g1_check_output.txt.
"""

import sys
import time
import random
from fractions import Fraction

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from vvmf import (A_ell, Ahat_ell, Phi, fhat, eta, e, points, rho_entry, fr2mp)  # noqa: E402

mp.mp.dps = 40
out = []


def log(s):
    print(s)
    out.append(s)


t0 = time.time()
random.seed(1)

# (1) ---------------------------------------------------------------------
log('(1) Zwegers laws for Ahat_3 (Bringmann 2018 Thm 2.4, ell = 3)')
worst = 0
for trial in range(4):
    tau = mp.mpc(random.uniform(-0.4, 0.4), random.uniform(0.8, 1.3))
    z1 = mp.mpc(random.uniform(-0.5, 0.5), random.uniform(-0.3, 0.3))
    z2 = mp.mpc(random.uniform(-0.5, 0.5), random.uniform(-0.3, 0.3))
    base = Ahat_ell(3, z1, z2, tau)
    for (n1, m1, n2, m2) in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, -1, 2)]:
        lhs = Ahat_ell(3, z1 + n1 * tau + m1, z2 + n2 * tau + m2, tau)
        rhs = ((-1) ** (3 * (n1 + m1)) * mp.expj(2 * mp.pi * z1 * (3 * n1 - n2)) * mp.expj(-2 * mp.pi * n1 * z2)
               * e(tau * (mp.mpf(3 * n1 * n1) / 2 - n1 * n2)) * base)
        err = abs(lhs - rhs) / abs(rhs)
        worst = max(worst, err)
    for g in [(0, -1, 1, 0), (1, 1, 0, 1), (2, -1, 5, -2), (1, 0, 3, 1)]:
        A, B, C, D = g
        j = C * tau + D
        lhs = Ahat_ell(3, z1 / j, z2 / j, (A * tau + B) / j)
        rhs = j * mp.expj(mp.pi * C * (-3 * z1 * z1 + 2 * z1 * z2) / j) * base
        err = abs(lhs - rhs) / abs(rhs)
        worst = max(worst, err)
log(f'    max relative error over 4 random (z1,z2,tau), 5 elliptic + 4 modular laws: {mp.nstr(worst, 3)}')

# (2) ---------------------------------------------------------------------
log('(2) holomorphic part of Phi(alpha; tau) = q^{-1/24} R(zeta;q)/(zeta^{1/2}-zeta^{-1/2})')


def Rser(alpha, tau):
    q = e(tau)
    z = e(alpha)
    return (1 - z) * A_ell(3, alpha, -tau, tau) * mp.expj(-3 * mp.pi * alpha) / (eta(tau) * e(-tau / 24))


for (l, u) in [(1, 8), (3, 8), (2, 9), (3, 10), (5, 12), (1, 6)]:
    al = mp.mpf(l) / u
    worst1 = worst2 = 0
    for y in (mp.mpf('0.7'), 1, 2):
        tau = mp.mpc(0.13, y)
        ph = Phi(al, tau, Fraction(0))
        # Phi = -zeta^{-1} Ahat_3(alpha, -tau)/eta (elliptic law (2.9))
        alt = -e(-al) * Ahat_ell(3, al, -tau, tau, [Fraction(1, 3), None, Fraction(-1, 3)]) / eta(tau)
        worst1 = max(worst1, abs(ph - alt))
        # in this form the completion terms have c = +-1/3: no sgn mismatch, purely nonholomorphic
        hol = e(-tau / 24) * Rser(al, tau) / (mp.expj(mp.pi * al) - mp.expj(-mp.pi * al))
        nonhol = -e(-al) * (Ahat_ell(3, al, -tau, tau, [Fraction(1, 3), None, Fraction(-1, 3)])
                            - A_ell(3, al, -tau, tau)) / eta(tau)
        worst2 = max(worst2, abs(ph - hol - nonhol))
    log(f'    l/u = {l}/{u}: |Phi - (-zeta^-1 Ahat_3(.,-tau)/eta)| = {mp.nstr(worst1, 3)}; '
        f'|Phi - q^(-1/24)R/(zeta^1/2-zeta^-1/2) - nonhol| = {mp.nstr(worst2, 3)}')

# check R series against the integer coefficients
from rc import A_exact  # noqa: E402
tau = mp.mpc(0.11, 0.9)
for (l, u) in [(1, 8), (5, 12)]:
    q = e(tau)
    ser = 1 + mp.fsum(A_exact(l, u, n, mp) * q ** n for n in range(1, 120))
    log(f'    R(zeta;q) Appell form vs sum A(l/u;n) q^n, l/u = {l}/{u}: '
        f'{mp.nstr(abs(Rser(mp.mpf(l)/u, tau) - ser), 3)}')

# (3) ---------------------------------------------------------------------
log('(3) vector-valued law fhat_x(g tau) = e(t) (c tau+d)^{1/2} fhat_y(tau), (y, t) = rho_entry(x, g)')
GAMMAS = [(0, -1, 1, 0), (1, 1, 0, 1), (1, 0, 1, 1), (2, -1, 5, -2), (1, -1, 3, -2), (-1, 0, 4, -1),
          (3, 1, 2, 1)]
for u in (8, 9, 10, 12, 6):
    pts = points(u)
    random.shuffle(pts)
    sel = pts[:5] + [(Fraction(0), Fraction(1, u))]
    worst = 0
    ncheck = 0
    for x in sel:
        for g in GAMMAS:
            A, B, C, D = g
            tau = mp.mpc(random.uniform(-0.3, 0.3), random.uniform(0.9, 1.2))
            y, t = rho_entry(x, g)
            j = C * tau + D
            lhs = fhat(x[0], x[1], (A * tau + B) / j)
            rhs = e(fr2mp(t)) * mp.sqrt(j) * fhat(y[0], y[1], tau)
            err = abs(lhs - rhs) / max(abs(rhs), mp.mpf(10) ** -30)
            worst = max(worst, err)
            ncheck += 1
    log(f'    u = {u:2d}: {ncheck} checks (6 points x {len(GAMMAS)} matrices), max rel. error {mp.nstr(worst, 3)}')


# (3b) ---------------------------------------------------------------------
log('(3b) exact holomorphic part hol_terms(a,b) (q-series, incl. the sgn-mismatch pieces of S):')
log('     fhat_x - hol_x - nonhol_x = 0, nonhol_x from erfc pieces only')
from vvmf import hol_terms, S, S_hol_terms, theta  # noqa: E402


def nonhol(a, b, tau):
    am, bm = fr2mp(a), fr2mp(b)
    z = am * tau + bm
    tot = mp.mpc(0)
    for v in (1, 2):
        c = a - Fraction(v, 3)
        Z = 3 * z - v * tau - 1
        full = S(Z, 3 * tau, c)
        hs = sum(w * (-1) ** int(nu - Fraction(1, 2)) * mp.expj(-mp.pi * fr2mp(nu) ** 2 * 3 * tau
                 - 2 * mp.pi * fr2mp(nu) * Z) for nu, w in S_hol_terms(c))
        tot += mp.mpc(0, 1) / 2 * e(v * z) * theta(v * tau + 1, 3 * tau) * (full - hs)
    return -e(-3 * am * am * tau / 2 - 3 * am * bm / 2) * tot / eta(tau)


for u in (8, 9, 10, 12):
    pts = points(u)
    random.shuffle(pts)
    worst = 0
    for x in pts[:6] + [(Fraction(1, 6), Fraction(1, 12)) if u == 12 else pts[7]]:
        tau = mp.mpc(0.07, 1.1)
        T = hol_terms(x[0], x[1], Fraction(40))
        h = mp.fsum(c * e(fr2mp(E) * tau) for E, c in T.items())
        worst = max(worst, abs(fhat(x[0], x[1], tau) - h - nonhol(x[0], x[1], tau)))
    log(f'    u = {u:2d}: 7 points, max |fhat - hol - nonhol| = {mp.nstr(worst, 3)}')


# (4) ----------------------------------------------------------------------
log('(4) harmonicity: Delta_{1/2} fhat_x = 0 (central differences, step 1e-8, 40 digits)')
for u in (8, 12):
    pts = points(u)
    worst = 0
    for x in pts[:4] + [(Fraction(1, 6), Fraction(1, 12)) if u == 12 else pts[5]]:
        x0_, y0_ = mp.mpf('0.083'), mp.mpf('0.97')
        hh = mp.mpf(10) ** -8
        f = lambda X, Y: fhat(x[0], x[1], mp.mpc(X, Y))
        f00 = f(x0_, y0_)
        fxp, fxm = f(x0_ + hh, y0_), f(x0_ - hh, y0_)
        fyp, fym = f(x0_, y0_ + hh), f(x0_, y0_ - hh)
        fxx = (fxp - 2 * f00 + fxm) / hh ** 2
        fyy = (fyp - 2 * f00 + fym) / hh ** 2
        fx = (fxp - fxm) / (2 * hh)
        fy = (fyp - fym) / (2 * hh)
        k = mp.mpf(1) / 2
        lap = -y0_ ** 2 * (fxx + fyy) + 1j * k * y0_ * (fx + 1j * fy)
        worst = max(worst, abs(lap) / abs(f00))
    log(f'    u = {u:2d}: 5 points, max |Delta_1/2 fhat|/|fhat| = {mp.nstr(worst, 3)}')

log(f'run time {time.time() - t0:.1f} s (mp.dps = {mp.mp.dps})')
open('g1_check_output.txt', 'w').write('\n'.join(out) + '\n')

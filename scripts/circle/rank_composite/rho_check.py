"""Exact checks on the representation rho_u of GAPS.md §1 (no analysis, Fractions only).

(i)   the monomial part M(g) (elliptic phases, permutation x -> r(x g)) is a homomorphism:
      M(g1 g2) = M(g1) M(g2) on all of X_u, for random g1, g2;
(ii)  together with psi^{-1} it is a representation of Mp2(Z): the phases t(x, g) of rho_entry satisfy
      t(x, g1 g2) = t(x, g1) + t(r(x g1), g2) + sigma(g1, g2), sigma the metaplectic cocycle of
      (c tau + d)^{1/2}, computed at a test point;
(iii) the x0 = (0, l/u) component on Gamma_1(u): rho_entry(x0, g) = (x0, t) with
      e(t) = psi(g)^{-1} mu(c, d, l, u),  mu(c,d,l,u) = e(3 c d l^2/(2u^2)) (-1)^{c l/u + floor(d l/u)}
      (Garvan, Trans. AMS 371 (2019), Thm 4.1 / Sun 2406.06294 (4.12) for u = p prime; tested here
      for composite u too), and mu = 1 on Gamma_1(2u^2).

Writes rho_check_output.txt.
"""

import sys
import math
import random
import time
import cmath
from fractions import Fraction

sys.path.insert(0, '.')
from vvmf import points, act, reduce_point, psi_eta, rho_entry  # noqa: E402

random.seed(7)
out = []


def log(s):
    print(s, flush=True)
    out.append(s)


def mat_mul(g1, g2):
    A, B, C, D = g1
    a, b, c, d = g2
    return (A * a + B * c, A * b + B * d, C * a + D * c, C * b + D * d)


def rand_sl2(maxe=12):
    while True:
        c = random.randint(-maxe, maxe)
        d = random.randint(-maxe, maxe)
        if math.gcd(c, d) != 1:
            continue
        # a d - b c = 1
        if d != 0:
            g, x, y = ext_gcd(d, c)
            # x d + y c = 1 -> a = x, b = -y
            a, b = x, -y
        else:
            a, b = 0, -1 if c == 1 else 1
        if a * d - b * c == 1:
            return (a, b, c, d)


def ext_gcd(a, b):
    if b == 0:
        return (a, 1 if a > 0 else -1, 0)
    g, x, y = ext_gcd(b, a % b)
    return (g, y, x - (a // b) * y)


def elliptic_part(x, g):
    a1, b1 = act(x, g)
    a0, b0, t = reduce_point(a1, b1)
    return (a0, b0), t


def sqrt_branch_sigma(g1, g2, tau=complex(0.123, 0.987)):
    """sigma with (c12 tau + d12)^{1/2} = (-1)^{2 sigma} (c1 g2tau + d1)^{1/2} (c2 tau + d2)^{1/2}."""
    A1, B1, C1, D1 = g1
    A2, B2, C2, D2 = g2
    g12 = mat_mul(g1, g2)
    g2tau = (A2 * tau + B2) / (C2 * tau + D2)
    lhs = cmath.sqrt(g12[2] * tau + g12[3])
    rhs = cmath.sqrt(C1 * g2tau + D1) * cmath.sqrt(C2 * tau + D2)
    r = lhs / rhs
    assert abs(abs(r) - 1) < 1e-9 and abs(r.imag) < 1e-9
    return Fraction(0) if r.real > 0 else Fraction(1, 2)


t0 = time.time()
for u in (8, 9, 10, 12, 46):
    X = points(u)
    bad1 = bad2 = 0
    for trial in range(60):
        g1, g2 = rand_sl2(), rand_sl2()
        g12 = mat_mul(g1, g2)
        sig = sqrt_branch_sigma(g1, g2)
        for x in X:
            y1, t1 = elliptic_part(x, g1)
            y2, t2 = elliptic_part(y1, g2)
            y12, t12 = elliptic_part(x, g12)
            if y12 != y2 or (t12 - t1 - t2) % 1 != 0:
                bad1 += 1
            z1, s1 = rho_entry(x, g1)
            z2, s2 = rho_entry(z1, g2)
            z12, s12 = rho_entry(x, g12)
            # fhat_x(g1 g2 tau) = e(s12) j12^{1/2} fhat_{z12}; also
            # = e(s1) (c1 g2tau + d1)^{1/2} e(s2) (c2 tau + d2)^{1/2} fhat_{z2}
            if z12 != z2 or (s12 - s1 - s2 - sig) % 1 != 0:
                bad2 += 1
    log(f'u = {u:2d}: |X_u| = {len(X)}; 60 random pairs (g1, g2): '
        f'M(g1 g2) = M(g1)M(g2) failures: {bad1}; metaplectic cocycle failures: {bad2}')

log('')
log('(iii) multiplier of fhat_{(0,l/u)} on Gamma_1(u) against mu(c,d,l,u) psi^{-1}')


def rand_gamma1(N, maxe=6):
    while True:
        c = N * random.randint(-maxe, maxe)
        d = 1 + N * random.randint(-maxe, maxe)
        if math.gcd(c, d) != 1:
            continue
        g, x, y = ext_gcd(d, c)
        a, b = x, -y
        if a * d - b * c == 1:
            return (a, b, c, d)


for u in (5, 7, 8, 9, 10, 12, 46):
    bad = 0
    triv_bad = 0
    nt = 0
    for l in range(1, u):
        if math.gcd(l, u) != 1:
            continue
        x0 = (Fraction(0), Fraction(l, u))
        for trial in range(40):
            g = rand_gamma1(u)
            A, B, C, D = g
            y, t = rho_entry(x0, g)
            mu = (Fraction(3 * C * D * l * l, 2 * u * u) + Fraction(C * l // u + (D * l) // u, 2)) % 1
            if y != x0 or (t + psi_eta(g) - mu) % 1 != 0:
                bad += 1
            g2 = rand_gamma1(2 * u * u, 3)
            y2, t2 = rho_entry(x0, g2)
            nt += 1
            if y2 != x0 or (t2 + psi_eta(g2)) % 1 != 0:
                triv_bad += 1
    log(f'u = {u:2d}: mismatches with mu (Gamma_1(u)): {bad};  nontrivial character on Gamma_1(2u^2): {triv_bad}/{nt}')

log(f'run time {time.time() - t0:.1f} s')
open('rho_check_output.txt', 'w').write('\n'.join(out) + '\n')

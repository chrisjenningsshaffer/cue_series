"""Direct check of the principal parts (Theorem A) against the q-series of R(zeta; q).

At tau = (h + i z)/k:  z^{1/2} [R - PP] / (omega e^{-pi z/12k})  should tend to
  c0  (the boundary constant term)  if beta = {k l/u} is 1/6 or 5/6,
  0   otherwise,
as z -> 0 (the remainder is c0 + O(|z|) + exponentially small).
"""

import sys
import math
from fractions import Fraction

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from rc import principal_parts_data, dedekind_s  # noqa: E402

mp.mp.dps = 60


def R_series(l, u, tau):
    q = mp.expj(2 * mp.pi * tau)
    zeta = mp.expj(2 * mp.pi * mp.mpf(l) / u)
    # Appell form
    S = mp.mpc(0)
    n = 0
    while True:
        t1 = (-1) ** n * q ** (n * (3 * n + 1) // 2) / (1 - zeta * q ** n)
        S += t1
        if n > 0:
            m = -n
            t2 = (-1) ** n * q ** (m * (3 * m + 1) // 2) / (1 - zeta * q ** m)
            S += t2
        else:
            t2 = 0
        if n > 5 and abs(t1) + abs(t2) < mp.mpf(10) ** (-mp.mp.dps + 5):
            break
        n += 1
    # (q;q)_oo by Euler's pentagonal theorem
    E = mp.mpc(0)
    n = 0
    while True:
        a = (-1) ** n * q ** (n * (3 * n - 1) // 2)
        b = (-1) ** n * q ** (n * (3 * n + 1) // 2) if n > 0 else 0
        E += a + b
        if n > 5 and abs(a) + abs(b) < mp.mpf(10) ** (-mp.mp.dps + 5):
            break
        n += 1
    return (1 - zeta) * S / E


def pp_value(l, u, h, k, z):
    s = mp.sin(mp.pi * l / u)
    tot = mp.mpc(0)
    for A, ph, nus, d in principal_parts_data(l, u, h, k):
        ph = ph % 1
        c = mp.mpf(A.numerator) / A.denominator * s * mp.expj(2 * mp.pi * mp.mpf(ph.numerator) / ph.denominator)
        if nus is not None:
            c /= mp.sin(mp.pi * nus / k)
        tot += c * mp.exp(2 * mp.pi * mp.mpf(d.numerator) / d.denominator / (k * z))
    sd = dedekind_s(h, k)
    om = mp.expj(mp.pi * mp.mpf(sd.numerator) / sd.denominator)
    return om, om * mp.exp(-mp.pi * z / (12 * k)) * z ** mp.mpf(-0.5) * tot


def c0_value(l, u, h, k):
    """Half residue at t = 1/6, n = 0 (constant term) when beta in {1/6, 5/6}."""
    alpha = Fraction(l, u)
    kal = k * alpha
    beta = kal - math.floor(kal)
    if beta not in (Fraction(1, 6), Fraction(5, 6)):
        return 0
    t = Fraction(1, 6)
    sigma = -1 if beta == Fraction(1, 6) else 1
    M0 = t + sigma * kal
    assert M0.denominator == 1
    hinv = pow(h, -1, k) if k > 1 else 0
    nu = (hinv * int(M0)) % k if k > 1 else 0
    j = (h * nu - int(M0)) // k
    s = mp.sin(mp.pi * l / u)
    ph = Fraction(3 * h * nu * nu - nu, 2 * k) % 1
    return 2 * (-sigma) * s * (-1) ** ((nu + j) % 2) * mp.expj(2 * mp.pi * mp.mpf(ph.numerator) / ph.denominator) / 2


def main1():
    cases = [(1, 6, 0, 1), (1, 12, 1, 2), (5, 12, 1, 2), (1, 8, 0, 1), (1, 8, 3, 8), (1, 4, 1, 2), (1, 2, 0, 1),
             (1, 10, 2, 5), (3, 10, 1, 3), (1, 9, 1, 4), (1, 12, 5, 12), (1, 12, 1, 7), (1, 18, 2, 3), (5, 12, 0, 1),
             (1, 14, 1, 2), (3, 16, 1, 5)]
    print('(l,u,h,k)  beta   c0   then  z^{1/2}(R-PP)/(omega e^{-pi z/12k})  at z = 0.08/k, 0.04/k, 0.02/k (+ small imaginary part)')
    for l, u, h, k in cases:
        beta = Fraction(k * l, u) % 1
        c0 = c0_value(l, u, h, k)
        vals = []
        for zr in (mp.mpf('0.08'), mp.mpf('0.04'), mp.mpf('0.02')):
            z = (zr + 0.3j * zr) / k
            tau = (h + 1j * z) / k
            R = R_series(l, u, tau)
            om, P = pp_value(l, u, h, k, z)
            rem = (R - P) * mp.sqrt(z) / (om * mp.exp(-mp.pi * z / (12 * k)))
            vals.append(mp.nstr(rem, 6))
        print((l, u, h, k), str(beta), mp.nstr(c0, 6), ' | ', '  '.join(vals))


def richardson(l, u, h, k, z0=mp.mpf('0.04'), steps=7):
    """Remainders at z_j = z0 2^{-j}(1+0.3i)/k, then Richardson in powers of z^{1/2}."""
    rs = []
    for j in range(steps):
        zabs = z0 * mp.mpf(2) ** (-j) / k
        # (q;q)_oo ~ e^{-pi/12kz} is computed by a cancelling sum: need twice the digits
        mp.mp.dps = 40 + 2 * int(2 * float(mp.pi) / 24 / (k * float(zabs)) / 2.3)
        z = z0 * mp.mpf(2) ** (-j) * (1 + 0.3j) / k
        tau = (h + 1j * z) / k
        R = R_series(l, u, tau)
        om, P = pp_value(l, u, h, k, z)
        rs.append((R - P) * mp.sqrt(z) / (om * mp.exp(-mp.pi * z / (12 * k))))
    # eliminate z^{1/2}, z, z^{3/2}, ...
    tab = rs[:]
    for p in range(1, steps):
        f = mp.sqrt(2) ** p
        tab = [(f * tab[i + 1] - tab[i]) / (f - 1) for i in range(len(tab) - 1)]
    return rs[-1], tab[0]


def main2():
    cases = [(1, 6, 0, 1), (1, 12, 1, 2), (5, 12, 1, 2), (1, 18, 2, 3), (1, 6, 1, 5), (1, 8, 0, 1), (1, 8, 3, 8),
             (1, 4, 1, 2), (1, 2, 0, 1), (1, 10, 2, 5), (3, 10, 1, 3), (1, 9, 1, 4), (1, 12, 5, 12), (5, 12, 0, 1),
             (1, 14, 1, 2), (3, 16, 1, 5), (1, 20, 3, 7)]
    print('\nRichardson extrapolation (z -> 0) of z^{1/2}(R-PP)/(omega e^{-pi z/12k}); expected limit c0')
    for l, u, h, k in cases:
        beta = Fraction(k * l, u) % 1
        c0 = c0_value(l, u, h, k)
        last, lim = richardson(l, u, h, k)
        print((l, u, h, k), 'beta =', str(beta), ' c0 =', mp.nstr(c0, 8), ' limit =', mp.nstr(lim, 8),
              ' |diff| =', mp.nstr(abs(lim - c0), 3))


main2()

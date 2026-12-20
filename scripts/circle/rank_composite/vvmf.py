"""The completed rank generating function as a nonholomorphic Jacobi form, and the
vector-valued harmonic Maass form obtained from it at torsion points (GAPS.md, G1).

Conventions (Zwegers; Bringmann, Res. Math. Sci. 5 (2018), Thm 2.4, quoting Zwegers):

  theta(z; tau) = sum_{nu in 1/2+Z} e^{pi i nu^2 tau + 2 pi i nu (z + 1/2)}
  S(z; tau)     = sum_{nu in 1/2+Z} [sgn(nu) - E((nu + Im z/Im tau) sqrt(2 Im tau))]
                                     (-1)^{nu-1/2} e^{-pi i nu^2 tau - 2 pi i nu z},
                  E(x) = 2 int_0^x e^{-pi t^2} dt = erf(sqrt(pi) x)
  A_l(z1, z2; tau) = e^{pi i l z1} sum_n (-1)^{l n} e^{2 pi i n z2} q^{l n(n+1)/2} / (1 - e^{2 pi i z1} q^n)
  Ahat_l = A_l + (i/2) sum_{v=0}^{l-1} e^{2 pi i v z1} theta(z2 + v tau + (l-1)/2; l tau)
                                     S(l z1 - z2 - v tau - (l-1)/2; l tau).

  Phi(z; tau) := -Ahat_3(z, 0; tau) / eta(tau)        (weight 1/2, index -3/2, multiplier psi^{-1})
  fhat_{(a,b)}(tau) := e(-3 a^2 tau/2 - 3 a b/2) Phi(a tau + b; tau).

Everything is mpmath; set mp.mp.dps before use.
"""

from __future__ import annotations

import math
from fractions import Fraction

import mpmath as mp


def e(x):
    return mp.expj(2 * mp.pi * x)


def fr2mp(x: Fraction):
    return mp.mpf(x.numerator) / x.denominator


# ---------------------------------------------------------------------------
# basic functions
# ---------------------------------------------------------------------------


def eta(tau):
    q = e(tau)
    s = mp.mpc(0)
    n = 0
    tol = mp.mpf(10) ** (-mp.mp.dps - 5)
    while True:
        a = (-1) ** n * q ** (n * (3 * n - 1) // 2)
        b = (-1) ** n * q ** (n * (3 * n + 1) // 2) if n else 0
        s += a + b
        if n > 2 and abs(a) < tol:
            break
        n += 1
    return e(tau / 24) * s


def theta(z, tau):
    """Zwegers' theta(z; tau)."""
    s = mp.mpc(0)
    v = mp.im(tau)
    # |term| = exp(-pi nu^2 v - 2 pi nu Im z); centre at nu0 = -Im z / v
    nu0 = -mp.im(z) / v
    N = int(mp.sqrt((mp.mp.dps + 10) * 2.31 / (mp.pi * v))) + 3
    c = int(mp.floor(nu0))
    for m in range(c - N, c + N + 1):
        nu = mp.mpf(m) + mp.mpf(1) / 2
        s += mp.expj(mp.pi * nu * nu * tau + 2 * mp.pi * nu * (z + mp.mpf(1) / 2))
    return s


def _sgn(x):
    return 0 if x == 0 else (1 if x > 0 else -1)


def S_hol_terms(cz: Fraction, nus_range=4):
    """The nu in 1/2+Z for which sgn(nu) != sgn(nu + c) or nu + c = 0, c = Im z/Im tau (exact).

    Returns list of (nu, weight) where weight = sgn(nu) - sgn(nu + c)  (sgn(0) = 0)."""
    out = []
    for m in range(-nus_range - abs(int(cz)) - 2, nus_range + abs(int(cz)) + 3):
        nu = Fraction(2 * m + 1, 2)
        w = _sgn(nu) - _sgn(nu + cz)
        if w != 0:
            out.append((nu, w))
    return out


def S(z, tau, c_exact: Fraction | None = None):
    """Zwegers' R(z; tau) (= Bringmann's S).  c_exact = Im z / Im tau if known exactly (to treat
    nu + c = 0 exactly)."""
    v = mp.im(tau)
    c = mp.im(z) / v if c_exact is None else fr2mp(c_exact)
    sq = mp.sqrt(2 * v)
    s = mp.mpc(0)
    N = int(mp.sqrt((mp.mp.dps + 10) * 2.31 / (mp.pi * v))) + 3
    cc = int(mp.floor(-c))
    for m in range(cc - N, cc + N + 1):
        nu = mp.mpf(m) + mp.mpf(1) / 2
        x = (nu + c)
        if c_exact is not None:
            xe = Fraction(2 * m + 1, 2) + c_exact
            if xe == 0:
                w = _sgn(nu)
                s += w * (-1) ** m * mp.expj(-mp.pi * nu * nu * tau - 2 * mp.pi * nu * z)
                continue
        sn = 1 if nu > 0 else -1
        sx = 1 if x > 0 else -1
        y = mp.sqrt(mp.pi) * abs(x) * sq
        if sn == sx:
            w = sn * mp.erfc(y)
        else:
            w = sn * (2 - mp.erfc(y))
        # (-1)^{nu - 1/2} = (-1)^m
        s += w * (-1) ** m * mp.expj(-mp.pi * nu * nu * tau - 2 * mp.pi * nu * z)
    return s


def A_ell(ell, z1, z2, tau):
    q = e(tau)
    w = e(z1)
    tol = mp.mpf(10) ** (-mp.mp.dps - 5)
    s = mp.mpc(0)
    n = 0
    while True:
        t = (-1) ** (ell * n) * e(n * z2) * q ** (ell * n * (n + 1) // 2) / (1 - w * q ** n)
        s += t
        t2 = 0
        if n:
            m = -n
            t2 = (-1) ** (ell * m) * e(m * z2) * q ** (ell * m * (m + 1) // 2) / (1 - w * q ** m)
            s += t2
        if n > 3 and abs(t) + abs(t2) < tol * (1 + abs(s)):
            break
        n += 1
    return mp.expj(mp.pi * ell * z1) * s


def Ahat_ell(ell, z1, z2, tau, cvals=None):
    """Zwegers' completion.  cvals[v] = exact Im(ell z1 - z2 - v tau - (ell-1)/2)/Im(ell tau) if known."""
    s = A_ell(ell, z1, z2, tau)
    half = mp.mpf(ell - 1) / 2
    for v in range(ell):
        th = theta(z2 + v * tau + half, ell * tau)
        if th == 0:
            continue
        ce = None if cvals is None else cvals[v]
        s += mp.mpc(0, 1) / 2 * e(v * z1) * th * S(ell * z1 - z2 - v * tau - half, ell * tau, ce)
    return s


def Phi(z, tau, a_exact: Fraction | None = None):
    """Phi(z; tau) = -Ahat_3(z, 0; tau)/eta(tau).  a_exact = Im z/Im tau (exact) if z = a tau + b."""
    cvals = None
    if a_exact is not None:
        cvals = [a_exact - Fraction(v, 3) for v in range(3)]
    return -Ahat_ell(3, z, 0, tau, cvals) / eta(tau)


def fhat(a: Fraction, b: Fraction, tau):
    am, bm = fr2mp(a), fr2mp(b)
    z = am * tau + bm
    return e(-3 * am * am * tau / 2 - 3 * am * bm / 2) * Phi(z, tau, a)


# ---------------------------------------------------------------------------
# the representation rho_u on the torsion points of exact order u
# ---------------------------------------------------------------------------


def points(u: int):
    """Representatives (a, b) in [0,1)^2 of the points of exact order u in (u^{-1}Z/Z)^2."""
    out = []
    for i in range(u):
        for j in range(u):
            if math.gcd(math.gcd(i, j), u) == 1:
                out.append((Fraction(i, u), Fraction(j, u)))
    return out


def reduce_point(a: Fraction, b: Fraction):
    """(a, b) = (a0, b0) + (lam, mu) with (a0, b0) in [0,1)^2.  Returns (a0, b0, phase) with
    fhat_{(a,b)} = phase * fhat_{(a0,b0)},  phase = (-1)^{lam+mu} e(-3/2 (a0 mu - b0 lam + lam mu))
    (exact: phase returned as a Fraction t with phase = e(t))."""
    lam = math.floor(a)
    mu = math.floor(b)
    a0, b0 = a - lam, b - mu
    t = Fraction(lam + mu, 2) - Fraction(3, 2) * (a0 * mu - b0 * lam + lam * mu)
    return a0, b0, t % 1


def act(x, g):
    """x gamma for a row vector x = (a, b) and gamma = (A, B, C, D)."""
    a, b = x
    A, B, C, D = g
    return (a * A + b * C, a * B + b * D)


def psi_eta(g):
    """eta multiplier: eta(g tau) = psi(g) (c tau + d)^{1/2} eta(tau), principal branch.
    Returned as an exact Fraction t with psi = e(t)."""
    A, B, C, D = g
    if C == 0:
        # g = +-T^B'; tau -> tau + B/D
        if D == 1:
            return Fraction(B, 24) % 1
        # D = -1: g tau = tau - B... (A=D=-1): tau + B/D = tau - B; (c tau + d)^{1/2} = i
        return (Fraction(-B, 24) - Fraction(1, 4)) % 1
    if C < 0:
        # (c tau + d)^{1/2} for -g: (-(c tau + d))^{1/2} = -i (c tau+d)^{1/2}?  handle by -g:
        # eta(g tau) = eta((-g) tau) = psi(-g)(-c tau - d)^{1/2} eta.  For Im tau>0 and c<0,
        # arg(c tau + d) in (-pi, 0), arg(-c tau - d) = arg(c tau+d) + pi, so
        # (-c tau - d)^{1/2} = i (c tau + d)^{1/2}.
        return (psi_eta((-A, -B, -C, -D)) + Fraction(1, 4)) % 1
    from rc import dedekind_s
    return (Fraction(A + D, 24 * C) - dedekind_s(D, C) / 2 - Fraction(1, 8)) % 1


def rho_entry(x, g):
    """For gamma = g: fhat_x(g tau) = e(t) (c tau + d)^{1/2} fhat_y(tau).  Returns (y, t)."""
    a1, b1 = act(x, g)
    a0, b0, t = reduce_point(a1, b1)
    return (a0, b0), (t - psi_eta(g)) % 1


# ---------------------------------------------------------------------------
# exact q-expansion of the holomorphic part of fhat_{(a,b)}, 0 <= a < 1
# ---------------------------------------------------------------------------


def _ptab(n):
    from rc import p
    return [p(m) for m in range(n + 1)]


def hol_terms(a: Fraction, b: Fraction, Emax: Fraction = Fraction(1)):
    """Holomorphic part of fhat_{(a,b)} as {exponent (Fraction): coefficient (mpc)}, all
    exponents < Emax.  Uses Phi = -Ahat_3(z,0)/eta; the completion terms with v = 1, 2 contribute
    holomorphic pieces exactly at the nu with sgn(nu) != sgn(nu + c) (and nu + c = 0),
    c = a - v/3.  Prefactor e(-3a^2 tau/2 - 3ab/2), 1/eta = q^{-1/24} sum p(m) q^m."""
    assert 0 <= a < 1
    pre_exp = -Fraction(3, 2) * a * a - Fraction(1, 24)
    pre_ph = -Fraction(3, 2) * a * b
    raw = {}  # exponent -> coefficient, before multiplying by 1/(q)_oo and prefactor; overall sign -1

    def add(ex, c):
        raw[ex] = raw.get(ex, 0) + c

    budget = Emax - pre_exp  # raw exponents must be < budget
    # A_3(z, 0) = e(3z/2) sum_n (-1)^n q^{3n(n+1)/2} / (1 - e(b) q^{n+a}),  e(3z/2) = q^{3a/2} e(3b/2)
    base_ex = Fraction(3, 2) * a
    ph0 = Fraction(3, 2) * b
    nmax = 2
    while Fraction(3 * nmax * (nmax - 1), 2) - 2 * nmax < budget + 10:
        nmax += 1
    for n in range(-nmax, nmax + 1):
        ex_n = base_ex + Fraction(3 * n * (n + 1), 2)
        sgn_n = (-1) ** (n % 2)
        s = n + a
        if s > 0:
            m = 0
            while ex_n + m * s < budget:
                add(ex_n + m * s, sgn_n * e(fr2mp(ph0 + m * b)))
                m += 1
        elif s < 0:
            m = 1
            while ex_n - m * s < budget:
                add(ex_n - m * s, -sgn_n * e(fr2mp(ph0 - m * b)))
                m += 1
        else:
            if ex_n < budget:
                add(ex_n, sgn_n * e(fr2mp(ph0)) / (1 - e(fr2mp(b))))
    # completion terms, v = 1, 2:  (i/2) e(v z) theta(v tau + 1; 3 tau) S_hol(3z - v tau - 1; 3 tau)
    for v in (1, 2):
        c = a - Fraction(v, 3)
        hs = S_hol_terms(c)
        if not hs:
            continue
        for nu, w in hs:
            # S_hol term: w (-1)^{nu-1/2} q^{-3 nu^2/2 - nu(3a - v)} e(-nu (3b - 1))
            exS = -Fraction(3, 2) * nu * nu - nu * (3 * a - v)
            phS = -nu * (3 * b - 1) + (nu - Fraction(1, 2)) / 2
            # theta(v tau + 1; 3 tau) = sum_mu q^{3mu^2/2 + mu v} e(3 mu/2)
            M = 0
            while True:
                found = False
                for mm in {M, -M - 1}:
                    mu = Fraction(2 * mm + 1, 2)
                    exT = Fraction(3, 2) * mu * mu + mu * v
                    ex = v * a + exT + exS
                    if ex < budget:
                        found = True
                        coef = mp.mpc(0, 1) / 2 * w * e(fr2mp(v * b + Fraction(3, 2) * mu + phS))
                        add(ex, coef)
                if not found and M > 3:
                    break
                M += 1
    # multiply by -(1/(q)_oo) and prefactor
    pt = _ptab(int(budget) + 5)
    out = {}
    for ex, c in raw.items():
        m = 0
        while ex + m < budget:
            E = ex + m + pre_exp
            out[E] = out.get(E, 0) - c * pt[m] * e(fr2mp(pre_ph))
            m += 1
    return {E: c for E, c in out.items() if abs(c) > mp.mpf(10) ** (-mp.mp.dps + 8)}


def principal_part(a: Fraction, b: Fraction):
    """[(m, c)] with m <= 0: the principal part (and constant term) of fhat_{(a,b)}."""
    t = hol_terms(a, b, Fraction(1, 10 ** 6))
    return sorted((E, c) for E, c in t.items() if E <= 0)

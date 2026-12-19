"""Numerical checks of every transformation law used (to ~25 digits).

 (a) eta:  eta((h+iz)/k) = e^{pi i (h-h')/(12k)} omega_{h,k}^{-1} z^{-1/2} eta((h'+i/z)/k),  hh' = -1 (k).
 (b) Andrews (1966) Thm 2.2 for f at even k:
     f(q) = (-1)^{k/2+1} e^{pi i (h'/2 - 3h'k/4)} omega_{h,k} z^{-1/2} e^{pi(1/z - z)/(12k)} f(q1)
            + (2/k) omega_{h,k} z^{1/2} e^{-pi z/(12k)} sum_{nu mod k} (-1)^nu e^{pi i h'(-3nu^2+nu)/k} I_{k,nu}(z)
     with q = e^{2 pi i (h+iz)/k}, q1 = e^{2 pi i (h'+i/z)/k},
     I_{k,nu}(z) = int_R e^{-3 pi z x^2/k} / cosh(pi i (nu-1/6)/k - pi z x/k) dx.
     We test which representatives h' make it exact. (The odd-k law, Andrews Thm 2.1,
     is checked in transform_check2.py.)
Writes transform_check_output.txt.
"""
import time, sys, os
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from common import omega, s_hk
from math import gcd

mp.mp.dps = 30
t0 = time.time()
out = []
P = out.append


def qpoch_inf(q):
    p = mp.mpf(1)
    n = 1
    while True:
        t = q ** n
        p *= (1 - t)
        if abs(t) < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
    return p


def eta(tau):
    q = mp.expjpi(2 * tau)
    return mp.expjpi(2 * tau / 24) * qpoch_inf(q)


def f_mock(q):
    s = mp.mpf(0); term = mp.mpf(1); n = 0
    while True:
        add = q ** (n * n) * term
        s += add
        if n > 3 and abs(add) < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
        term /= (1 + q ** n) ** 2
    return s


def omega_mock(q):
    s = mp.mpf(0); n = 0
    den = (1 - q)  # (q;q^2)_{n+1}
    while True:
        add = q ** (2 * n * (n + 1)) / den ** 2
        s += add
        if n > 3 and abs(add) < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
        den *= (1 - q ** (2 * n + 1))
    return s


def I_mordell(k, nu, z):
    g = lambda x: mp.exp(-3 * mp.pi * z * x * x / k) / mp.cosh(1j * mp.pi * (nu - mp.mpf(1) / 6) / k - mp.pi * z * x / k)
    return mp.quad(g, [-mp.inf, -2, 0, 2, mp.inf])


def f_rhs(h, k, z, hp):
    om = omega(h, k, mp)
    q1 = mp.expjpi(2 * (hp + 1j / z) / k)
    assert k % 2 == 0, "even k only; the odd-k law is checked in transform_check2.py"
    main = (-1) ** (k // 2 + 1) * mp.expjpi(mp.mpf(hp) / 2 - mp.mpf(3 * hp * k) / 4) * om * z ** (-0.5) \
        * mp.exp(mp.pi * (1 / z - z) / (12 * k)) * f_mock(q1)
    S = sum((-1) ** nu * mp.expjpi(mp.mpf(hp * (-3 * nu * nu + nu)) / k) * I_mordell(k, nu, z) for nu in range(k))
    mord = 2 * om * z ** 0.5 * mp.exp(-mp.pi * z / (12 * k)) / k * S
    return main + mord, main, mord


if __name__ == "__main__":
    # (a) eta
    P("(a) eta transformation, |lhs/rhs - 1|:")
    for (h, k) in [(0, 1), (1, 2), (1, 3), (2, 5), (3, 8), (5, 12), (7, 10)]:
        z = mp.mpf('0.4') + 0.3j
        hp = (-pow(h, -1, k)) % k if k > 1 else 0
        lhs = eta((h + 1j * z) / k)
        rhs = mp.expjpi(mp.mpf(h - hp) / (12 * k)) / omega(h, k, mp) * z ** (-0.5) * eta((hp + 1j / z) / k)
        P(f"   h/k={h}/{k}: {mp.nstr(abs(lhs / rhs - 1), 3)}")

    # (b) f transformation: which h' work?
    P("")
    P("(b) Andrews transformation of f, even k:  |lhs - rhs| / |lhs| for several representatives h' of -1/h mod k")
    cases = [(1, 2), (1, 4), (3, 4), (1, 6), (5, 6), (1, 8), (3, 8), (5, 8), (1, 10), (3, 10), (1, 12), (5, 12), (7, 12)]
    for (h, k) in cases:
        z = (mp.mpf('0.35') + 0.25j) * (1 if k < 6 else mp.mpf(k) / 6)
        q = mp.expjpi(2 * (h + 1j * z) / k)
        lhs = f_mock(q)
        base = (-pow(h, -1, k)) % k if k > 1 else 0
        res = []
        for j in range(0, 8):
            hp = base + j * k
            if k > 1 and (h * hp + 1) % k:
                continue
            rhs, main, mord = f_rhs(h, k, z, hp)
            res.append((hp, float(abs(lhs - rhs) / abs(lhs))))
        good = [hp for hp, e in res if e < 1e-20]
        P(f"   h/k={h}/{k}: h' tested {[r[0] for r in res]}; exact for h' in {good}  "
          f"(h' mod 4: {[g % 4 for g in good]}, mod 8: {[g % 8 for g in good]}, mod 2k: {[g % (2*k) for g in good]})")
    P(f"\nrun time {time.time() - t0:.1f} s")
    with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))
